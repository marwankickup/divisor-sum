# Divisor Sum

![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)
![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/marwankickup/divisor-sum/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/marwankickup/divisor-sum/reward.svg)

Entry for the make.fun bounty [128 Big Numbers Divisor Sum: Fastest Python](https://make.fun/bounties/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063).

`main.py` reads the case file from the input directory (`/input/<id>.in`,
or `$MAKEFUN_INPUT_DIR` locally) and writes sigma(X) — the sum of all
positive divisors of X — one value per line to `/output/<id>.out`
(or `$MAKEFUN_OUTPUT_DIR`), for up to 128 integers below 2^62.

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test valid below 2^64, and Pollard's rho with Brent's
cycle search (batched gcd, fresh polynomial constant on retry) to
factor each number; sigma is the exact product of (p^(e+1) - 1)/(p - 1)
over its prime powers. Python 3.13 standard library only.

## License

MIT — see [LICENSE](LICENSE).
