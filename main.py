#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62 into primes, fast.

Strategy, cheapest test first:
  1. Strip small prime factors by trial division with every prime below 1000
     (one gcd against their product finds most of them in a single shot).
  2. Deterministic Miller-Rabin for 64-bit integers (the known 7-base set),
     so primes -- the common hard-looking case -- finish immediately.
  3. Brent's variant of Pollard's rho with batched gcd for the remaining
     composites, recursing on both halves.

Repeated inputs are answered from a cache. Input comes from the single file
in /input (or $MAKEFUN_INPUT_DIR) and the answer goes to the matching file
in /output; with no input directory file, stdin/stdout are used instead.
"""

import os
import sys
from math import gcd

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _small_primes()
_SMALL_PRODUCT = 1
for _p in _SMALL:
    _SMALL_PRODUCT *= _p


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    # r = exponent of 2 in n - 1, via the lowest set bit (no loop needed).
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic seeds: same input, same run, every time.
    y = 2
    c = 1
    m = 128
    while True:
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                # This polynomial failed; try the next constant.
                c += 1
                y = 2 + c
                q = 1
                continue
        return g


def _factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _pollard_brent(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor(n):
    out = []
    # One gcd tells us whether any small prime divides n at all.
    if gcd(n, _SMALL_PRODUCT) != 1:
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        _factor_into(n, out)
    out.sort()
    return out


def solve(text):
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return ""
    count = nums[0]
    values = nums[1 : 1 + count]
    cache = {}
    lines = []
    for v in values:
        line = cache.get(v)
        if line is None:
            line = " ".join(map(str, factor(v)))
            cache[v] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = [f for f in sorted(os.listdir(in_dir)) if f.endswith(".in")]
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            text = fh.read()
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
            fh.write(solve(text))
    else:
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
