"""Sum of divisors for up to 128 integers, exact and fast.

Strategy: a sieve of the primes below 100000 computed at startup, batched-gcd
stripping of those primes, deterministic Miller-Rabin, and Pollard-Brent rho
for whatever composite cofactor is left.  Stdlib only.
"""

import os
import sys
from math import gcd, isqrt

SIEVE_LIMIT = 100_000
WINDOW_CAP = 1 << 62
MASK64 = (1 << 64) - 1

# Deterministic Miller-Rabin bases, valid for every n < 3.3e24.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
TINY_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

# Numerical Recipes 64-bit LCG constants.
LCG_MUL = 6364136223846793005
LCG_ADD = 1442695040888963407
RHO_BATCH = 128


def sieve_primes(limit):
    """All primes below limit, from a bytearray sieve."""
    composite = bytearray(limit)
    composite[0] = composite[1] = 1
    for p in range(2, isqrt(limit - 1) + 1):
        if not composite[p]:
            start = p * p
            composite[start:limit:p] = b"\x01" * (((limit - 1 - start) // p) + 1)
    return [i for i in range(limit) if not composite[i]]


def is_prime(n):
    """Deterministic Miller-Rabin for n < 3.3e24 (7-base set)."""
    if n < 2:
        return False
    for p in TINY_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in MR_BASES:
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


def build_windows(primes):
    """Split the prime list into windows whose product stays below 2^62."""
    windows = []
    start = 0
    product = 1
    for i, p in enumerate(primes):
        if product * p >= WINDOW_CAP:
            windows.append((start, i, product))
            start = i
            product = p
        else:
            product *= p
    if product > 1:
        windows.append((start, len(primes), product))
    return windows


def pollard_brent(n):
    """Return a non-trivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    root = isqrt(n)
    if root * root == n:
        return root

    state = n ^ 0x9E3779B97F4A7C15

    def lcg():
        nonlocal state
        state = (state * LCG_MUL + LCG_ADD) & MASK64
        return state

    gcd_local = gcd

    while True:
        y = 2 + lcg() % (n - 2)
        c = 1 + lcg() % (n - 1)
        g = 1
        r = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            q = 1
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(RHO_BATCH, r - k)):
                    y = (y * y + c) % n
                    diff = x - y
                    q = q * (diff if diff >= 0 else -diff) % n
                g = gcd_local(q, n)
                k += RHO_BATCH
            r <<= 1
        if g == n:
            g = 1
            y = ys
            while g == 1:
                y = (y * y + c) % n
                diff = x - y
                g = gcd_local(diff if diff >= 0 else -diff, n)
        if g != n:
            return g


def factorize(n, primes, windows, factors):
    """Fill factors[p] += exponent for every prime factor of n."""
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        for lo, hi, product in windows:
            g = gcd(m, product)
            if g > 1:
                for i in range(lo, hi):
                    p = primes[i]
                    if g % p == 0:
                        while m % p == 0:
                            factors[p] = factors.get(p, 0) + 1
                            m //= p
                        if m == 1:
                            break
                if m == 1:
                    break
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        d = pollard_brent(m)
        stack.append(d)
        stack.append(m // d)


def sigma(factors):
    total = 1
    for p, k in factors.items():
        total *= (p ** (k + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = (
        sys.argv[1]
        if len(sys.argv) > 1
        else os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    )
    out_dir = (
        sys.argv[2]
        if len(sys.argv) > 2
        else os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    )

    entries = sorted(
        name
        for name in os.listdir(in_dir)
        if os.path.isfile(os.path.join(in_dir, name))
    )
    name = entries[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    values = [int(tok) for tok in tokens[1 : 1 + count]]

    primes = sieve_primes(SIEVE_LIMIT)
    windows = build_windows(primes)

    cache = {}
    lines = []
    for x in values:
        result = cache.get(x)
        if result is None:
            factors = {}
            factorize(x, primes, windows, factors)
            result = sigma(factors)
            cache[x] = result
        lines.append(str(result))

    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(name)[0]
    with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
