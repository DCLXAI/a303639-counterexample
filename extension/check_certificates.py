#!/usr/bin/env python3
"""Certificate checker for any n claimed to have A303639(n) = 0. Standard library only.

Usage: python3 extension/check_certificates.py extension/certificates/certificates_29828941947.json

The format is that of certificates/certificates.json. With B(k) = binomial(2k+1, k), the checker re-derives
from n alone every pair (c, d), c <= d, with B(c) + B(d) <= n, and checks for each pair that
  1. a certificate is present (and that no certificate is given for a pair that does not qualify),
  2. r = n - B(c) - B(d) is stated correctly and r > 0,
  3. p is prime (plain trial division), p == 3 (mod 4), e is odd, p^e divides r and p^(e+1) does not.
By Fermat's two-squares theorem such an r is not a sum of two squares, so n has no representation
n = a^2 + b^2 + B(c) + B(d). Unlike certificates/check_certificates.py, nothing here is specific to one n,
and the checks are explicit tests rather than assert statements, so they also run under python -O.
"""
import json
import sys
from math import comb, isqrt


def is_prime(m):
    if m < 2:
        return False
    if m % 2 == 0:
        return m == 2
    for f in range(3, isqrt(m) + 1, 2):
        if m % f == 0:
            return False
    return True


def fail(message):
    sys.exit("INVALID: " + message)


data = json.load(open(sys.argv[1], encoding="utf-8"))
n = data["n"]
certs = {}
for c in data["certificates"]:
    if (c["c"], c["d"]) in certs:
        fail(f"pair {(c['c'], c['d'])} appears twice")
    certs[(c["c"], c["d"])] = c
B = []
while comb(2 * len(B) + 1, len(B)) <= n:
    B.append(comb(2 * len(B) + 1, len(B)))
pairs = [(i, j) for i in range(len(B)) for j in range(i, len(B)) if B[i] + B[j] <= n]
if set(certs) != set(pairs):
    fail(f"pair list differs: missing {sorted(set(pairs) - set(certs))}, extra {sorted(set(certs) - set(pairs))}")
if data.get("count", len(pairs)) != len(pairs):
    fail(f"count is {data['count']}, but {len(pairs)} pairs qualify")
for i, j in pairs:
    c = certs[(i, j)]
    r, p, e = n - B[i] - B[j], c["p"], c["e"]
    if c["Bc"] != B[i] or c["Bd"] != B[j] or c["r"] != r or r <= 0:
        fail(f"pair {(i, j)}: wrong B(c), B(d) or r")
    if p % 4 != 3 or e % 2 != 1 or not is_prime(p):
        fail(f"pair {(i, j)}: p = {p}, e = {e} is not a prime == 3 (mod 4) with odd exponent")
    if r % p**e != 0 or r % p ** (e + 1) == 0:
        fail(f"pair {(i, j)}: {p}^{e} does not divide r exactly")
print(f"ALL {len(pairs)} CERTIFICATES VALID -> A303639({n}) = 0")
