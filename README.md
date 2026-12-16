# Divisor Sum Sprint

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ukyo9k/divisor-sum-sprint-dec16/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ukyo9k/divisor-sum-sprint-dec16/reward.svg)

Entry for the make.fun bounty [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` reads N (1 to 128) and N integers X (2 to 2^62 - 1) from
`/input/<id>.in` and writes sigma(X), the sum of all positive divisors of
each X, one per line to `/output/<id>.out`.

Approach: strip small prime factors, deterministic Miller-Rabin for
64-bit integers (the seven-base set valid below 2^64), an exact
integer-square-root shortcut for squares, and Pollard's rho with
Brent's cycle search and batched gcd for the remaining composites.
Sigma is then the product of (p^(e+1) - 1) / (p - 1) over the prime
factorisation, in exact integer arithmetic. Repeated inputs are cached.
