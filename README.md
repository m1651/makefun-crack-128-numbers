# Crack 128 Big Numbers: Fastest Python Factorer

A fast pure-Python prime factorer for the make.fun bounty: it reads up to
128 integers below 2^62 from `/input/<id>.in` and writes each number's
prime factors (non-decreasing, with multiplicity) to `/output/<id>.out`.

The pipeline is trial division by the primes below 1000 batched through
primorial-chunk gcds, a perfect-square fast path, deterministic
Miller-Rabin (size-tiered prime bases, and the seven bases proven exact
below 2^64), and Pollard's rho with Brent's cycle search and batched
gcd — with one Pollard p-1 attempt (a single C-level `pow` to the
lcm(1..5000) exponent) once a rho search runs long enough that the
smallest factor must be large. Duplicate inputs are cached and every
choice is deterministic, so repeated runs write identical bytes.

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/m1651/makefun-crack-128-numbers/rank.svg)](https://make.fun/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/m1651/makefun-crack-128-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
