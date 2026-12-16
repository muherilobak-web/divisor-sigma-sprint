# divisor-sigma-sprint

![bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/muherilobak-web/divisor-sigma-sprint/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/muherilobak-web/divisor-sigma-sprint/reward.svg)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given up to 128 integers below 2^62, print sigma(X) — the sum of all
positive divisors of X — for each, exactly, as fast as pure Python can.

## How it works

`main.py` is standard-library-only Python. Per input number:

1. **Small factors in one gcd.** A single C-implemented `gcd` against the
   primorial of all primes up to 2000 reveals every small prime factor at
   once; the distinct primes inside that gcd are recovered by walking a
   segment tree of sub-primorials, again with gcds only.
2. **Perfect powers peeled early.** Squares via `isqrt`, cubes and fifth
   powers via float roots with exact verification — a squared or cubed
   large prime never reaches the factoring stage.
3. **Deterministic primality.** Miller–Rabin with small bases below proven
   thresholds and the known 7-base set that is exact below 2^64 above them,
   so strong pseudoprimes and Carmichael numbers are still caught. A
   remainder with no small factor and no room for two large ones is prime
   for free.
4. **Batched Pollard–Brent rho.** The hard composites left over from the
   whole input are factored together over the product of a few moduli at a
   time (CRT batching), so one Python loop iteration advances several
   numbers at once inside C big-integer arithmetic, with batched gcds.
   Survivors of a first capped rho pass get a staged Pollard p-1 probe
   (lcm exponents up to 6000, each stage one C `pow()` over their
   product modulus) before rho resumes. Polynomial
   constants rotate deterministically on any stall, so runs are
   byte-identical.

Sigma is then assembled from the factorisation with exact integer
arithmetic, duplicates are cached, and the whole answer is written in one
go.

## Running locally

In the grading setup the program reads the single file in `/input/` and
writes the matching file in `/output/`. For local testing, when `/input`
is absent it falls back to stdin/stdout:

```sh
printf '3\n12\n999999937\n2305843009213693952\n' | python3 -P -s main.py
# 28
# 999999938
# 4611686018427387903
```

Input format: first line `N`, then `N` lines each holding one `X`
(`2 <= X <= 2^62 - 1`). Output: `sigma(X)` per line, in input order.

## License

MIT — see [LICENSE](LICENSE).

---

Built for [make.fun](https://make.fun/r/bt57jd3y) — join with my referral
link: https://make.fun/r/bt57jd3y
