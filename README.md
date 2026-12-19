# makefun-divisor-sum-128

[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/wavekasipat/makefun-divisor-sum-128/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/wavekasipat/makefun-divisor-sum-128/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Fastest-python solver for make.fun's "128 Big Numbers Divisor Sum": exact
sigma(X) for up to 128 integers, 2 <= X <= 2^62-1, inside a 0.75 s wall cap.
Trial division by the 305 odd primes below 2048, Miller-Rabin to the seven
bases exact below 2^64, exact isqrt square peel before primality, Pollard rho
with Brent's cycle search rotating constant and start (survives the hidden
tests' rho-hostile semiprimes and gcd-batch restarts), sigma from the
factorization. Pure stdlib, deterministic across runs.

## Run it

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063) ·</sub>
