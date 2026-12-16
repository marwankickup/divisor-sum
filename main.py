"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Reads the single case file in the input directory and writes one
sigma value per input number, in order, to the output directory.

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test valid for every n < 2^64, and Pollard's rho with
Brent's cycle search (batched gcd) to split what remains. Brent
retries with a fresh polynomial constant and start whenever a cycle
closes without exposing a factor. sigma is then the product over
prime powers p^e of (1 + p + ... + p^e), in exact integer arithmetic.
"""

import os
from math import gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(limit) if sieve[i]]


SMALL_PRIMES = _primes_below(1000)

# Bases that decide primality for every n < 2^64 (Sinclair's set).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_SMALL_CHECK = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

_PRIME_CACHE = {}


def is_prime(n):
    cached = _PRIME_CACHE.get(n)
    if cached is not None:
        return cached
    result = _is_prime_uncached(n)
    _PRIME_CACHE[n] = result
    return result


def _is_prime_uncached(n):
    if n < 2:
        return False
    for p in _SMALL_CHECK:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent_attempt(n, c, y):
    """One Brent run for polynomial x^2 + c starting at y.

    Returns a nontrivial divisor, or n when this run's cycle closed
    without exposing one (the caller then retries with new values).
    Differences are folded into the gcd accumulator four at a time
    before reducing modulo n, which keeps the hot loop lean; the sign
    of a difference does not matter for the gcd test.
    """
    gcd_local = gcd
    m = 256
    g = 1
    r = 1
    q = 1
    x = y
    ys = y
    while g == 1:
        x = y
        left = r
        while left:
            y = (y * y + c) % n
            left -= 1
        k = 0
        while k < r and g == 1:
            ys = y
            take = m if m < r - k else r - k
            while take >= 4:
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                d2 = x - y
                y = (y * y + c) % n
                d3 = x - y
                y = (y * y + c) % n
                q = (q * d1 * d2 * d3 * (x - y)) % n
                take -= 4
            while take:
                y = (y * y + c) % n
                q = (q * (x - y)) % n
                take -= 1
            g = gcd_local(q, n)
            k += m
        r <<= 1
        if r > (1 << 20):
            # Far beyond the collision scale of any factor below 2^31;
            # only a pathological walk gets here, so re-roll it.
            return n
    if g == n:
        # Replay the last batch one step at a time to isolate the factor.
        g = 1
        steps = 0
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd_local(x - ys, n)
            steps += 1
            if steps > m + 2:
                return n
    return g


def _splitmix64(z):
    z = (z + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return z ^ (z >> 31)


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    attempt = 0
    while True:
        c = attempt + 1
        if c % n == 0 or c % n == n - 2:
            attempt += 1
            continue
        # A start hashed from n itself: deterministic across runs, but
        # different numbers do not all walk the same unlucky path.
        y = _splitmix64(n + attempt * 0x9E3779B97F4A7C15) % n
        if y < 2:
            y += 2
        d = _brent_attempt(n, c, y)
        if 1 < d < n:
            return d
        attempt += 1


_FACTOR_CACHE = {}
_SPLIT_CACHE = {}


def _factor_into(n, factors):
    """Add the prime factorization of n (> 1) into the factors dict."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        known = _FACTOR_CACHE.get(m)
        if known is not None:
            for p, e in known.items():
                factors[p] = factors.get(p, 0) + e
            continue
        if is_prime(m):
            _FACTOR_CACHE[m] = {m: 1}
            factors[m] = factors.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _SPLIT_CACHE.get(m)
        if d is None:
            d = pollard_brent(m)
            _SPLIT_CACHE[m] = d
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    if x == 1:
        return 1
    factors = {}
    n = x
    leftover_is_prime = False
    for p in SMALL_PRIMES:
        if p * p > n:
            leftover_is_prime = True
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
            if n == 1:
                break
    if n > 1:
        if leftover_is_prime:
            factors[n] = factors.get(n, 0) + 1
        else:
            _factor_into(n, factors)
    result = 1
    for p, e in factors.items():
        term = 1
        total = 1
        for _ in range(e):
            term *= p
            total += term
        result *= total
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    if not names:
        names = sorted(os.listdir(in_dir))
    case_name = names[0]
    case_id = case_name[:-3] if case_name.endswith(".in") else case_name
    with open(os.path.join(in_dir, case_name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data]
    count = numbers[0] if numbers else 0
    values = numbers[1:1 + count]
    cache = {}
    lines = []
    for x in values:
        got = cache.get(x)
        if got is None:
            got = sigma(x)
            cache[x] = got
        lines.append(str(got))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, case_id + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
