"""Divisor Sum Sprint: exact sigma(X) for X up to 2^62 - 1, fastest Python.

Reads /input/<id>.in and writes /output/<id>.out in grading (program/v1
file channels; stdin is closed there). Falls back to stdin/stdout only when
no /input file exists, for local runs.

Method: strip factors of two, batch trial division by the odd primes below
10000 through one gcd against their product (extraction then walks 64-prime
chunks, one gcd per chunk), perfect square / cube shortcuts, a deterministic
Miller-Rabin test (tiered by size, the 7-base set for < 2^64 above the
largest tier), a short Fermat search for close factors, and Pollard's rho
with Brent cycle search, batched gcd and a four-step batched product
accumulation for the rest. Sigma is built multiplicatively from the
factorization. Random-looking Pollard starts are derived deterministically
from n (splitmix64), so two runs write identical bytes.
"""

import os
import sys
from math import gcd, isqrt

# --- small primes below 10000 (odd only; 2 is stripped by bit tricks) ------
_sieve = bytearray(b"\x01") * 10000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 100):
    if _sieve[_i]:
        _sieve[_i * _i:10000:_i] = b"\x00" * ((9999 - _i * _i) // _i + 1)
_PRIMES = tuple(_i for _i in range(3, 10000, 2) if _sieve[_i])
_P = 1
_CHUNKS = []
_cp = 1
_cc = 0
for _p in _PRIMES:
    _P *= _p
    _cp *= _p
    _cc += 1
    if _cc == 64:
        _CHUNKS.append(_cp)
        _cp = 1
        _cc = 0
if _cc:
    _CHUNKS.append(_cp)
del _sieve, _i, _p, _cp, _cc

_MASK64 = (1 << 64) - 1
# Deterministic Miller-Rabin bases for n < 2^64 (Sinclair's set).
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    # Tiered deterministic bases: first-k prime bases are proven below the
    # smallest strong pseudoprime to them; above the last tier use the
    # 7-base set proven for every n < 2^64.
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        # The 7-base set is proven for every n < 2^64 and needs fewer
        # powmods than the 8- and 9-prime tiers above this bound.
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    seed = (n ^ 0x9E3779B97F4A7C15) & _MASK64
    while True:
        # splitmix64 steps: deterministic pseudo-random y and c from n.
        seed = (seed + 0x9E3779B97F4A7C15) & _MASK64
        z = seed
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
        z ^= z >> 31
        y = z % n
        seed = (seed + 0x9E3779B97F4A7C15) & _MASK64
        z = seed
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
        z ^= z >> 31
        c = z % (n - 1) + 1
        if c == n - 2:
            c = 1
        m = 512
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                # Four differences accumulate into q before each mod:
                # measured ~40% faster per step than a mod every step.
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y)
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y)
                q %= n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 22:
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue
        if 1 < g < n:
            return g
        # g == 1 after the r cap, or a dead cycle: retry with a fresh seed.


def _icbrt(n):
    r = int(round(n ** (1.0 / 3.0)))
    if r < 1:
        r = 1
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    while r * r * r > n:
        r -= 1
    return r


def _collect(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    # Square and cube checks first: isqrt is far cheaper than a Miller-Rabin
    # powmod, and the squares test is full of prime squares.
    r = isqrt(n)
    if r * r == n:
        sub = []
        _collect(r, sub)
        out.extend(sub)
        out.extend(sub)
        return
    r = _icbrt(n)
    if r * r * r == n:
        sub = []
        _collect(r, sub)
        out.extend(sub)
        out.extend(sub)
        out.extend(sub)
        return
    if _is_prime(n):
        out.append(n)
        return
    # Short Fermat search: wins quickly when the factors are close (128
    # steps catch a factor gap up to ~2^20 near 2^31, including the
    # float-sqrt close-prime trap, which needs a single step).
    a = isqrt(n)
    if a * a < n:
        a += 1
    for _ in range(128):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            d = a - b
            if d > 1:
                _collect(d, out)
                _collect(n // d, out)
                return
        a += 1
    d = _pollard(n)
    _collect(d, out)
    _collect(n // d, out)


def _sigma(n):
    if n == 1:
        return 1
    res = 1
    e = (n & -n).bit_length() - 1
    if e:
        res = (1 << (e + 1)) - 1
        n >>= e
        if n == 1:
            return res
    g = gcd(n, _P)
    if g > 1:
        # Extract the small factors chunk by chunk: one gcd per chunk of
        # 64 primes skips every prime that cannot divide g.
        for ci in range(len(_CHUNKS)):
            if g == 1 or n == 1:
                break
            cg = gcd(g, _CHUNKS[ci])
            if cg == 1:
                continue
            for p in _PRIMES[ci * 64:(ci + 1) * 64]:
                if cg % p == 0:
                    cnt = 0
                    while n % p == 0:
                        n //= p
                        cnt += 1
                    res *= (pow(p, cnt + 1) - 1) // (p - 1)
                    while cg % p == 0:
                        cg //= p
                    while g % p == 0:
                        g //= p
                    if cg == 1 or n == 1:
                        break
        if n == 1:
            return res
    factors = []
    _collect(n, factors)
    factors.sort()
    i = 0
    nf = len(factors)
    while i < nf:
        p = factors[i]
        term = 1
        pp = 1
        while i < nf and factors[i] == p:
            pp *= p
            term += pp
            i += 1
        res *= term
    return res


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = [x for x in os.listdir(in_dir) if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        out = b""
    else:
        count = nums[0]
        xs = nums[1:1 + count] if count >= 0 else nums[1:]
        cache = {}
        lines = []
        append = lines.append
        for x in xs:
            v = cache.get(x)
            if v is None:
                v = _sigma(x)
                cache[x] = v
            append(str(v))
        out = ("\n".join(lines) + "\n").encode() if lines else b""
    if out_path is not None:
        with open(out_path, "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
