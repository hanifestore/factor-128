# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/hanifestore/factor-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/hanifestore/factor-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
**[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/competitions/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)**
— $2 total prize (1st $1.00 / 2nd $0.60 / 3rd $0.40), free entry.
Deadline: 19 Dec 2026, 08:00 WIB (19 Dec 2026, 01:00 UTC).

## What it does

`main.py` (Python 3.13, standard library only) reads `N` (1–128) and `N`
integers `X` (2 to 2^62 − 1) from `/input/<id>.in` and writes the prime
factors of each `X`, non-decreasing with multiplicity, one line per `X`,
to `/output/<id>.out`. With no `/input` file it falls back to stdin/stdout
for the brief's local sample check.

## How it is fast

- **Batch trial division** — the primorial of the primes ≤ 1000 is reduced
  modulo every input at once through a product/remainder tree, so all
  small factors of all numbers fall out of one gcd per number instead of
  168 trial divisions each. Smooth numbers and repeated small factors
  finish here.
- **Deterministic Miller–Rabin** — the proven 7-base set for 64-bit
  integers (2, 325, 9375, 28178, 450775, 9780504, 1795265022), with
  cheaper proven base sets under their thresholds, certifies prime
  cofactors; strong pseudoprimes and Carmichael numbers are judged
  correctly, and Pollard rho never runs on a prime.
- **Perfect powers** — squares and cubes split by root extraction
  (`isqrt`, float cube root verified exactly).
- **Batched Pollard p−1** — one stage with exponent lcm(1..1000), four
  moduli packed into a single C-level `pow`, catches every factor whose
  p−1 is 1000-smooth before any rho work (about half the composite
  cofactors in the public practice/full examples).
- **Brent's Pollard rho** — batched gcd over products of 64 differences,
  an unrolled inner loop with the product reduced every 8 steps, and the
  anchor block growing 2.5× per phase (the growth factor that minimised
  mean steps in simulation). Deterministic seed and polynomials, so two
  runs write identical bytes.

Duplicates are factored once; parsing is one `split` + C-level
`map(int, ...)`.

Verified locally: all 4 kit examples match the reference byte for byte;
fuzz batches (uniform, primes, semiprimes, prime powers, Carmichael and
strong-pseudoprime specials including 3825123056546413051, 2^61 − 1,
2^62 − 57, 2^62 − 1) and synthetic worst-case mixes (128 primes, 5
semiprimes with both factors near 2^31 plus 6 above 2^24, uniform 128,
smooth 128, prime powers 128) all verify factor-by-factor (product and
primality). Local wall times on this VM including ~25 ms interpreter
start: practice example ~90 ms, full example ~97 ms, 128 primes ~38 ms,
hard semiprime mix ~200 ms, uniform 128 ~128 ms.
