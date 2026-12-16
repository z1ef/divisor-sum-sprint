# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/z1ef/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/z1ef/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest exact sum-of-divisors solver for up to 128 integers up to 2^62 - 1, in Python 3.13 (standard library only). Batch trial division by the primes below 10000 through a single gcd (chunked extraction, one gcd per 64-prime chunk), perfect square and cube shortcuts, tiered deterministic Miller-Rabin (the 7-base set proven for < 2^64 at the top tier), a short Fermat search for close factors, and Pollard's rho with Brent cycle search, batched gcd and four-step batched product accumulation for hard semiprimes. Pollard starts are seeded deterministically from each n, so repeated runs write identical bytes. Reads `/input/<id>.in` and writes `/output/<id>.out` in grading; falls back to stdin/stdout when no `/input` file is present.

## Run it

```sh
python3 -P -s main.py
```

## Input / output

Line 1 is `N` (1 to 128). Each of the next `N` lines holds one integer `X` between 2 and 4611686018427387903 (2^62 - 1). Output is one line per `X`, in input order: sigma(X), the sum of all positive divisors of `X` (1 and `X` included), as an exact integer.

---

<sub>Entered on [make.fun](https://make.fun/?ref=3p1xdg1h&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
