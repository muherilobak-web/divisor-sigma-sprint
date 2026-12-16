#!/usr/bin/env python3
"""Sigma(X) for up to 128 integers below 2^62, as fast as pure Python allows.

Method, per number:
  1. One gcd against the primorial of the primes up to SMALL_B strips every
     small prime factor at once (the gcd is a single C call); the distinct
     primes inside that gcd are recovered by walking a segment tree of
     sub-primorials, again with C gcds only.
  2. Perfect powers are peeled off with isqrt / float root checks, so a
     squared or cubed large prime never reaches the rho stage.
  3. Primality is deterministic Miller-Rabin: small bases below proven
     thresholds, and the known 7-base set that is exact below 2^64 above
     them.  A remainder no larger than SMALL_B**2 with no small factor is
     prime for free.
  4. Remaining hard composites from the whole input are factored together
     with batched Pollard-Brent rho over the product of a few moduli at a
     time, so one Python loop iteration advances several numbers at once
     inside C big-integer arithmetic.  Survivors of a first capped rho pass
     (the genuinely expensive ones) get a batched Pollard p-1 probe -- one
     C pow() over their product modulus -- before rho resumes.
     Polynomial constants rotate deterministically whenever a run stalls
     or collapses, so two runs produce byte-identical output.
"""

import os
from math import gcd, isqrt

SMALL_B = 2000
P1_STAGES = (1000, 3000, 6000)
RHO_GROUP = 8
RHO_BLOCK = 64
RHO_CAP = 512  # first-pass Brent r limit before the p-1 probe
RHO_C0 = 11  # first polynomial constant; x^2+1 from 2 has planted failures
P1_GROUP = 6  # numbers per product modulus in the p-1 probe


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_PRIMES = _primes_upto(SMALL_B)


def _build_tree(lo, hi):
    if hi - lo == 1:
        return (lo, hi, _PRIMES[lo], None, None)
    mid = (lo + hi) // 2
    left = _build_tree(lo, mid)
    right = _build_tree(mid, hi)
    return (lo, hi, left[2] * right[2], left, right)


_TREE = _build_tree(0, len(_PRIMES))
_PRIMORIAL = _TREE[2]
_PRIME_SQ_LIMIT = SMALL_B * SMALL_B


def _strip_small(n, fac):
    """Remove prime factors <= SMALL_B from n, recording them in fac."""
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    stack = [(_TREE, g)]
    while stack:
        node, gg = stack.pop()
        lo, hi, prim, left, right = node
        if hi - lo == 1:
            p = _PRIMES[lo]
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = fac.get(p, 0) + e
            continue
        gl = gcd(gg, left[2])
        if gl > 1:
            stack.append((left, gl))
            gr = gg // gl
        else:
            gr = gg
        if gr > 1:
            # gg is squarefree and its primes split across the halves, so
            # gr > 1 guarantees right-half primes are present.
            stack.append((right, gr))
    return n


# --- deterministic Miller-Rabin ----------------------------------------------

_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # exact < 2^64


def _is_prime(n):
    """Deterministic for n < 2^64.  Caller guarantees n is odd, > SMALL_B,
    and free of prime factors <= SMALL_B (so coprime to every base)."""
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _MR_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


# --- perfect powers ------------------------------------------------------------


def _perfect_power(n):
    """Return (root, exponent) if n is a perfect power, else None.

    Squares via isqrt (exact).  Cubes and fifth powers via float root with
    exact verification of nearby candidates; higher exponents are squares
    or cubes of a smaller power, and p**k for k >= 7 with p > SMALL_B
    exceeds 2^62, so square/cube/fifth cover everything that can remain
    after small factors are stripped.
    """
    r = isqrt(n)
    if r * r == n:
        return r, 2
    if n % 9 in (1, 8):  # cubes coprime to 3 are +-1 mod 9
        c = round(n ** (1.0 / 3.0))
        for cand in (c - 1, c, c + 1):
            if cand > 1 and cand * cand * cand == n:
                return cand, 3
    if n % 11 in (1, 10):  # fifth powers coprime to 11 are +-1 mod 11
        f = round(n ** 0.2)
        for cand in (f - 1, f, f + 1):
            if cand > 1 and cand ** 5 == n:
                return cand, 5
    return None


# --- batched Pollard p-1 probe -------------------------------------------------


def _lcm_upto(limit):
    result = 1
    for p in _primes_upto(limit):
        pe = p
        while pe * p <= limit:
            pe *= p
        result *= pe
    return result


def _p1_ratios():
    ratios = []
    prev = 1
    for bound in P1_STAGES:
        e = _lcm_upto(bound)
        ratios.append(e // prev)
        prev = e
    return ratios


_P1_RATIOS = None  # computed lazily on first probe use


def _p1_probe(ns):
    """Split what we can of ns with staged p-1, in product-modulus groups.

    Each stage raises the previous stage's value to the ratio of the two
    lcm exponents, so members split early drop out of the modulus before
    the expensive stage.  A gcd of exactly n means every prime factor is
    smooth in p-1 at that bound; those are left for rho.
    """
    found = {}
    if not P1_STAGES or not ns:
        return found
    global _P1_RATIOS
    if _P1_RATIOS is None:
        _P1_RATIOS = _p1_ratios()
    ns = sorted(ns, reverse=True)
    for i in range(0, len(ns), P1_GROUP):
        members = ns[i : i + P1_GROUP]
        prod = 1
        for n in members:
            prod *= n
        a = 2
        for ratio in _P1_RATIOS:
            a = pow(a, ratio, prod)
            still = []
            for n in members:
                g = gcd(a - 1, n)
                if 1 < g < n:
                    found[n] = g
                else:
                    still.append(n)
            if not still:
                break
            if len(still) < len(members):
                members = still
                prod = 1
                for n in members:
                    prod *= n
                a %= prod
    return found


# --- batched Pollard-Brent rho ---------------------------------------------------


def _rho_scalar(n, c):
    """Plain Brent rho for one n; returns a nontrivial factor or None."""
    y = 2
    r = 1
    q = 1
    g = 1
    x = ys = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = RHO_BLOCK if RHO_BLOCK < r - k else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += lim
        r <<= 1
        if r > 1 << 17:
            return None
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return None
    return g


def _rho_group(state, result, retry, r_limit):
    """Run Brent rho over prod(members) until all split, the r limit is
    hit, or the run collapses.  state is [members, y, r, c]; returns the
    surviving state or None.  Splits go to result, collapsed members to
    retry."""
    members, y, r, c = state
    prod = 1
    for n in members:
        prod *= n
    y %= prod
    q = 1
    while members:
        if r_limit and r > r_limit:
            return [members, y, r, c]
        x = y
        for _ in range(r):
            y = (y * y + c) % prod
        k = 0
        while k < r and members:
            ys = y
            xs = x
            lim = RHO_BLOCK if RHO_BLOCK < r - k else r - k
            for _ in range(lim):
                y = (y * y + c) % prod
                q = q * (x - y) % prod
            g = gcd(q, prod)
            k += lim
            if g == 1:
                continue
            q = 1
            still = []
            for n in members:
                gn = gcd(g, n)
                if gn == 1:
                    still.append(n)
                elif gn < n:
                    result[n] = gn
                else:
                    yy = ys % n
                    xx = xs % n
                    f = None
                    for _ in range(lim):
                        yy = (yy * yy + c) % n
                        gg = gcd(xx - yy, n)
                        if gg == n:
                            break
                        if gg > 1:
                            f = gg
                            break
                    if f:
                        result[n] = f
                    else:
                        retry.append(n)
            if len(still) == len(members):
                continue
            members = still
            if not members:
                return None
            prod = 1
            for n in members:
                prod *= n
            x %= prod
            y %= prod
        r <<= 1
        if r > 1 << 17:
            retry.extend(members)
            return None
    return None


def _drop_split(states, splits):
    kept = []
    for st in states:
        st[0] = [n for n in st[0] if n not in splits]
        if st[0]:
            kept.append(st)
    return kept


def _rho_batch(ns):
    """Split every n in ns (hard composites, distinct).  Returns {n: factor}."""
    result = {}
    pending = sorted(ns, reverse=True)
    c = RHO_C0
    while pending:
        groups = [
            [pending[i : i + RHO_GROUP], 2, 1, c]
            for i in range(0, len(pending), RHO_GROUP)
        ]
        pending = []
        states = []
        for st in groups:
            st = _rho_group(st, result, pending, RHO_CAP)
            if st is not None:
                states.append(st)
        if states and P1_STAGES:
            survivors = [n for st in states for n in st[0]]
            splits = _p1_probe(survivors)
            if splits:
                result.update(splits)
                states = _drop_split(states, splits)
        for st in states:
            _rho_group(st, result, pending, 0)
        c += 1
        if c > 64:  # deterministic last resort, should never happen
            for n in pending:
                for cc in range(1, 1000):
                    f = _rho_scalar(n, cc)
                    if f:
                        result[n] = f
                        break
            pending = []
    return result


# --- driver ----------------------------------------------------------------------


def sigma_all(xs):
    """sigma(x) for each x in xs, in order, duplicates cached."""
    cache = {}
    work = []
    seen = set()
    for i, x in enumerate(xs):
        if x in seen:
            continue
        seen.add(x)
        fac = {}
        r = _strip_small(x, fac)
        work.append([i, x, fac, r])
    stack = [(w, w[3], 1) for w in work]
    while stack:
        hard = []
        hard_seen = set()
        deferred = []
        while stack:
            w, r, mult = stack.pop()
            if r == 1:
                continue
            if r <= _PRIME_SQ_LIMIT:
                w[2][r] = w[2].get(r, 0) + mult
                continue
            pp = _perfect_power(r)
            if pp is not None:
                root, e = pp
                stack.append((w, root, mult * e))
                continue
            if _is_prime(r):
                w[2][r] = w[2].get(r, 0) + mult
                continue
            if r not in hard_seen:
                hard_seen.add(r)
                hard.append(r)
            deferred.append((w, r, mult))
        if not deferred:
            break
        splits = _rho_batch(hard)
        for w, r, mult in deferred:
            f = splits[r]
            stack.append((w, f, mult))
            stack.append((w, r // f, mult))
    for w in work:
        i, x, fac, _r = w
        s = 1
        for p, e in fac.items():
            s *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
        cache[x] = s
    return [cache[x] for x in xs]


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(input_dir)
    except OSError:
        names = None
    if names is not None:
        ins = sorted(name for name in names if name.endswith(".in"))
        if not ins:
            return
        name = ins[0]
        with open(os.path.join(input_dir, name), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        xs = nums[1 : 1 + nums[0]] if nums else []
        result = "\n".join(map(str, sigma_all(xs))) + "\n"
        os.makedirs(output_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "w") as fh:
            fh.write(result)
    else:
        # Local testing fallback: stdin -> stdout.
        import sys

        data = sys.stdin.buffer.read()
        nums = list(map(int, data.split()))
        xs = nums[1 : 1 + nums[0]] if nums else []
        sys.stdout.write("\n".join(map(str, sigma_all(xs))) + "\n")


if __name__ == "__main__":
    main()
