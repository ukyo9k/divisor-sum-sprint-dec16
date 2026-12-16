import os
from math import gcd, isqrt, prod

# Primes below 2000, sieved once at start, and their product.  One gcd
# against the primorial tells whether n has any small prime factor at
# all, which is far cheaper than trial-dividing by every small prime.
_sieve = bytearray(b"\x01") * 2000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 45):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
SMALL = [i for i in range(2000) if _sieve[i]]
PRIMORIAL = prod(SMALL)
del _sieve, _i

# Deterministic Miller-Rabin bases for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Callers guarantee n has no prime factor below 2000 (sigma strips
    # them, and every factor of the remainder inherits that), so this
    # is Miller-Rabin only.  The seven bases decide every n < 2^64,
    # including the strong pseudoprimes to small prime bases.
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho).

    Differences are accumulated into q eight at a time with a single
    modular reduction, and signed (gcd ignores the sign), which
    measurably beats a reduction and an abs() per step.  If a whole
    block collapses to gcd == n, backtrack through it step by step;
    if that still gives n (the x^2 + c walk cycled modulo both
    factors at once), retry with the next constant.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                while steps >= 8:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    steps -= 8
                while steps:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    steps -= 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    # Exact square check first: a prime square near 2^62 would
    # otherwise cost a full Pollard rho run to split.
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if n < 4000000:
        # No prime factor below 2000, so a composite would be at
        # least 2000^2; anything smaller here is prime.
        out[n] = out.get(n, 0) + 1
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Cube check (integer Newton, ~1us) before rho: a prime cube
    # p^3 with p near 2^20 would otherwise take ~sqrt(p) rho steps.
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    if x * x * x == n:
        sub = {}
        factor(x, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 3 * e
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    fac = {}
    # Strip small factors.  gcd(n, primorial) is the product of the
    # distinct small primes dividing n; factoring that (usually tiny)
    # number names them without trial-dividing n by all 303 primes.
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if g > 1:  # what is left of g is itself prime
            e = 0
            while n % g == 0:
                n //= g
                e += 1
            fac[g] = e
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    out = []
    for n in nums:
        v = cache.get(n)
        if v is None:
            v = sigma(n)
            cache[n] = v
        out.append(str(v))
    with open("/output/" + name[:-3] + ".out", "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
