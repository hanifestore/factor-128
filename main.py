import os
import sys
from math import gcd, isqrt

# Prime factors of up to 128 integers below 2^62, fastest exact route:
#   1. batch trial division: one primorial (primes <= 1000) is reduced
#      modulo every input at once through a product/remainder tree, so
#      all small factors of all numbers fall out of 128 gcds;
#   2. deterministic Miller-Rabin for 64-bit integers (the 7-base set
#      2, 325, 9375, 28178, 450775, 9780504, 1795265022, with cheaper
#      proven base sets below their thresholds) certifies prime
#      cofactors, so Pollard rho never runs on a prime;
#   3. perfect squares/cubes split by root extraction;
#   4. one batched Pollard p-1 stage (exponent lcm(1..1000), four moduli
#      packed into a single C-level pow) catches factors whose p-1 is
#      1000-smooth before any rho work;
#   5. Brent's Pollard rho with batched gcd (product of 64 differences
#      per gcd, unrolled inner loop, anchor block growing 2.5x, the
#      growth factor minimising mean steps in simulation) splits what
#      is left.  Deterministic seeds/polynomials: two runs write
#      identical bytes.

_B = 1000


def _primes_upto(bound):
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(bound + 1) if sieve[i]]


_PRIMES = _primes_upto(_B)


def _primorial():
    level = _PRIMES[:]
    while len(level) > 1:
        level = [
            level[i] * level[i + 1] if i + 1 < len(level) else level[i]
            for i in range(0, len(level), 2)
        ]
    return level[0]


_PRIMORIAL = _primorial()


def _pminus1_exponent():
    exponent = 1
    for p in _PRIMES:
        power = p
        while power * p <= _B:
            power *= p
        exponent *= power
    return exponent


_P1_EXPONENT = _pminus1_exponent()
_P1_DIVISOR = {}
_PRIME_CACHE = {}


def _small_gcds(numbers):
    """gcd(n, primorial) for every n, via a remainder tree."""
    if len(numbers) == 1:
        return [gcd(numbers[0], _PRIMORIAL)]
    tree = [numbers]
    level = numbers
    while len(level) > 1:
        level = [
            level[i] * level[i + 1] if i + 1 < len(level) else level[i]
            for i in range(0, len(level), 2)
        ]
        tree.append(level)
    remainders = [_PRIMORIAL % tree[-1][0]]
    for level in reversed(tree[:-1]):
        remainders = [remainders[i // 2] % level[i] for i in range(len(level))]
    return [gcd(n, r) for n, r in zip(numbers, remainders)]


def _is_prime(n):
    hit = _PRIME_CACHE.get(n)
    if hit is not None:
        return hit
    result = _is_prime_uncached(n)
    _PRIME_CACHE[n] = result
    return result


def _is_prime_uncached(n):
    if n < 1000000:
        # No factor <= 1000 survived trial division and sqrt(n) <= 1000.
        return True
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard(n):
    """One nontrivial divisor of composite n (Brent, batched gcd)."""
    c = 1
    while True:
        y = 2
        r = 1
        while r <= 1 << 21:
            x = y
            left = r
            while left:
                chunk = 64 if left > 64 else left
                ys = y
                q = 1
                k = chunk
                while k >= 16:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    k -= 16
                while k:
                    y = (y * y + c) % n
                    q *= x - y
                    k -= 1
                g = gcd(q, n)
                if g > 1:
                    if g < n:
                        return g
                    # Both factors landed in one batch: replay it.
                    for _ in range(chunk):
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                        if g > 1:
                            break
                    if 1 < g < n:
                        return g
                    break  # unlucky polynomial: retry with next c
                left -= chunk
            else:
                r = r * 5 // 2
                if r <= left:
                    r = left + 1
                continue
            break
        c += 1


_CACHE = {}


def _factor_cofactor(m):
    """Prime factors of m, which has no prime factor <= 1000."""
    if m == 1:
        return []
    hit = _CACHE.get(m)
    if hit is not None:
        return hit
    root = isqrt(m)
    if root * root == m:
        half = _factor_cofactor(root)
        result = half + half
    elif _is_prime(m):
        result = [m]
    else:
        cube = _cube_root(m)
        result = None
        if cube is not None:
            third = _factor_cofactor(cube)
            result = third + third + third
        if result is None:
            d = _P1_DIVISOR.get(m)
            if d is None:
                d = _pollard(m)
            result = _factor_cofactor(d) + _factor_cofactor(m // d)
    _CACHE[m] = result
    return result


def _cube_root(m):
    cube = round(m ** (1.0 / 3.0))
    for cand in (cube - 2, cube - 1, cube, cube + 1, cube + 2):
        if cand > 1 and cand * cand * cand == m:
            return cand
    return None


def _pminus1_stage(cofactors):
    candidates = []
    for m in cofactors:
        if m < 1 << 40 or m in _P1_DIVISOR:
            continue
        root = isqrt(m)
        if root * root == m or _cube_root(m) is not None or _is_prime(m):
            continue
        candidates.append(m)
    for i in range(0, len(candidates), 4):
        group = candidates[i : i + 4]
        modulus = 1
        for m in group:
            modulus *= m
        g = gcd(pow(2, _P1_EXPONENT, modulus) - 1, modulus)
        if g > 1:
            for m in group:
                d = gcd(g, m)
                if 1 < d < m:
                    _P1_DIVISOR[m] = d


def _factor_all(numbers):
    unique = list(dict.fromkeys(numbers))
    gcds = _small_gcds(unique)
    stripped = []
    for n, g in zip(unique, gcds):
        factors = []
        m = n
        if g > 1:
            rest = g
            for p in _PRIMES:
                if rest == 1:
                    break
                if p * p > rest:
                    p = rest
                    while m % p == 0:
                        factors.append(p)
                        m //= p
                    break
                if rest % p == 0:
                    while rest % p == 0:
                        rest //= p
                    while m % p == 0:
                        factors.append(p)
                        m //= p
        stripped.append((n, factors, m))
    _pminus1_stage([m for _, _, m in stripped])
    solved = {}
    for n, factors, m in stripped:
        factors += _factor_cofactor(m)
        factors.sort()
        solved[n] = factors
    return [" ".join(map(str, solved[n])) for n in numbers]


def main():
    in_dir = "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    if name is None:
        data = sys.stdin.buffer.read()
        tokens = list(map(int, data.split()))
        numbers = tokens[1 : 1 + tokens[0]] if tokens else []
        sys.stdout.write("\n".join(_factor_all(numbers)) + "\n")
        return
    with open(os.path.join(in_dir, name), "rb") as handle:
        tokens = list(map(int, handle.read().split()))
    numbers = tokens[1 : 1 + tokens[0]]
    out = "\n".join(_factor_all(numbers)) + "\n"
    os.makedirs("/output", exist_ok=True)
    with open(os.path.join("/output", name[:-3] + ".out"), "w") as handle:
        handle.write(out)


if __name__ == "__main__":
    main()
