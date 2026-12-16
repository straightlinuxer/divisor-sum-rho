import os
import sys
from array import array
from math import gcd, isqrt

MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_WIN_CAP = 1 << 62

_here = os.path.dirname(os.path.abspath(__file__))


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    if not n & 1:
        return 2
    if n % 3 == 0:
        return 3
    if isqrt(n) ** 2 == n:
        return isqrt(n)
    seed = n
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & 0x7FFFFFFFFFFFFFFF
        y = 2 + seed % (n - 2)
        seed = (seed * 6364136223846793005 + 1442695040888963407) & 0x7FFFFFFFFFFFFFFF
        c = 1 + seed % (n - 1)
        m = 128
        g = r = q = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    d = x - y
                    q = q * (d if d >= 0 else -d) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            y = ys
            while g == 1:
                y = (y * y + c) % n
                d = x - y
                g = gcd(d if d >= 0 else -d, n)
        if g != n:
            return g


def load_windows():
    with open(os.path.join(_here, "table.bin"), "rb") as f:
        primes = array("I")
        primes.frombytes(f.read())
    windows = []
    lo = 0
    prod = 1
    for i, p in enumerate(primes):
        if prod * p >= _WIN_CAP:
            windows.append((lo, i, prod))
            lo = i
            prod = p
        else:
            prod *= p
    if prod > 1:
        windows.append((lo, len(primes), prod))
    return primes, windows


def factorize(n, primes, windows, fac):
    for p in (2, 3, 5, 7, 11, 13):
        while not n % p:
            fac[p] = fac.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        stripped = False
        for lo, hi, prod in windows:
            g = gcd(m, prod)
            if g > 1:
                for i in range(lo, hi):
                    p = primes[i]
                    if not g % p:
                        while not m % p:
                            fac[p] = fac.get(p, 0) + 1
                            m //= p
                if m == 1:
                    break
        if m == 1:
            continue
        if is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        g = pollard_brent(m)
        stack.append(g)
        stack.append(m // g)


def sigma_from_fac(fac):
    s = 1
    for p, k in fac.items():
        s *= (p ** (k + 1) - 1) // (p - 1)
    return s


def main():
    indir = sys.argv[1] if len(sys.argv) > 1 else "/input"
    inpath = os.path.join(indir, os.listdir(indir)[0])
    with open(inpath, "rb") as f:
        data = f.read().split()
    n = int(data[0])
    xs = [int(v) for v in data[1 : 1 + n]]
    primes, windows = load_windows()
    cache = {}
    out = []
    for x in xs:
        s = cache.get(x)
        if s is None:
            fac = {}
            factorize(x, primes, windows, fac)
            s = sigma_from_fac(fac)
            cache[x] = s
        out.append(str(s))
    outdir = sys.argv[2] if len(sys.argv) > 2 else "/output"
    os.makedirs(outdir, exist_ok=True)
    test_id = os.path.splitext(os.listdir(indir)[0])[0]
    with open(os.path.join(outdir, test_id + ".out"), "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")


main()
