[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/oy-builds/crack128-pollard-20261215/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/oy-builds/crack128-pollard-20261215/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

`main.py` factors up to 128 integers below 2^62 into primes, reading
`/input/<id>.in` and writing `/output/<id>.out` (it also works as a
stdin/stdout filter for local checks).

Approach:

- Small factors below 1000 are stripped with a single gcd against the
  product of those primes; the gcd itself names the distinct small
  factors present, so no trial-division scan is wasted on numbers
  that have none.
- Perfect squares split by their integer root, and primality is
  decided by deterministic Miller-Rabin (the seven Sinclair bases for
  the full range below 2^64, shorter proven base sets for smaller
  numbers), so strong pseudoprimes and Carmichael numbers are still
  factored, never reported prime.
- Remaining composites get a short individual Pollard-Brent walk,
  which clears the easy ones. The hard survivors are then walked
  together: one Brent sequence modulo the product of their moduli,
  merged by CRT from where each individual walk stopped, projects
  onto a Brent walk modulo each survivor. A batched gcd against the
  product reports a factor for whichever survivor's walk collides,
  resolved survivors drop out, and the modulus shrinks — so the
  shared walk costs far less than walking each hard semiprime alone.
- Everything is deterministic (fixed polynomial and start), duplicate
  inputs are factored once, and results are sorted non-decreasing.
