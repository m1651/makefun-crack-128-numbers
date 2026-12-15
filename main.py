"""Fast prime factorisation of batches of integers below 2^62.

Pipeline per number: trial division by the primes below 1000 (batched
through gcds against primorial chunks, so most chunks are dismissed by
one C-level gcd), a perfect-square check, a deterministic Miller-Rabin
test (size-tiered prime bases below the known strong-pseudoprime
thresholds, and the seven bases proven to decide every integer below
2^64 above them), then Pollard's rho with Brent's cycle search and
batched gcd for whatever composite remains.  Rho pauses once, when the
search has run long enough that the smallest factor must be large, for
a Pollard p-1 attempt: raising 2 to lcm(1..5000) modulo n is one
C-level pow, and it splits the number whenever a prime factor p has
5000-smooth p-1, which is roughly a quarter of balanced semiprimes.

Everything is deterministic: rho starts and polynomials are derived
from the number being split and the attempt count, never from a clock
or an unseeded random source, so two runs write identical bytes.
"""

import os
import sys
from math import gcd, isqrt, prod


def _small_primes(limit):
    sieve = bytearray(limit)
    for i in range(2, isqrt(limit) + 1):
        if not sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x01" * ((limit - 1 - start) // step + 1)
    return [i for i in range(2, limit) if not sieve[i]]


def _trial_chunks():
    """Group the primes below 1000 into chunks whose product is about
    512 bits: gcd(m, product) == 1 dismisses a whole chunk at once."""
    chunks = []
    cur = []
    cur_prod = 1
    for p in _small_primes(1000):
        if cur_prod.bit_length() > 512:
            chunks.append((cur_prod, cur))
            cur = []
            cur_prod = 1
        cur.append(p)
        cur_prod *= p
    chunks.append((cur_prod, cur))
    return chunks


CHUNKS = _trial_chunks()

# Deterministic Miller-Rabin base sets.  For the first-prime tiers the
# bound is the smallest strong pseudoprime to that many prime bases, so
# below the bound those bases decide primality exactly.  The last set is
# the well-known seven bases that decide every integer below 2^64.
_TIERS = (
    (3215031751, (2, 3, 5, 7)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64.  The caller guarantees n >= 10^6
    with no prime factor below 1000, so no small-case handling here."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    bases = _BASES_64
    for bound, tier in _TIERS:
        if n < bound:
            bases = tier
            break
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


_PM1_EXPONENT = None


def _pm1_exponent():
    """lcm(1..5000), built lazily on the first hard composite so easy
    batches never pay for it."""
    global _PM1_EXPONENT
    if _PM1_EXPONENT is None:
        parts = []
        for p in _small_primes(5000):
            v = p
            while v * p <= 5000:
                v *= p
            parts.append(v)
        _PM1_EXPONENT = prod(parts)
    return _PM1_EXPONENT


def _rho(n):
    """Return a nontrivial divisor of composite odd n (Pollard-Brent,
    with one Pollard p-1 attempt once the search runs long)."""
    attempt = 0
    pm1_done = False
    while True:
        attempt += 1
        # Deterministic start and polynomial constant per (n, attempt).
        y = (n // 3 + attempt * 2654435761) % n
        c = attempt
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            if not pm1_done and r >= 8192 and n >= (1 << 52):
                # No collision yet: the smallest factor is large, so a
                # p-1 attempt is worth its one big pow.
                pm1_done = True
                g = gcd(pow(2, _pm1_exponent(), n) - 1, n)
                if 1 < g < n:
                    return g
                g = 1
            x = y
            if r >= 4:
                for _ in range(r // 4):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 256 if r - k > 256 else r - k
                if step >= 4:
                    for _ in range(step // 4):
                        y = (y * y + c) % n
                        q *= abs(x - y)
                        y = (y * y + c) % n
                        q *= abs(x - y)
                        y = (y * y + c) % n
                        q *= abs(x - y)
                        y = (y * y + c) % n
                        q *= abs(x - y)
                        q %= n
                for _ in range(step % 4):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # The batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        # Degenerate polynomial for this n; retry with the next attempt.


def _factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    m = n
    for chunk_prod, primes in CHUNKS:
        if m == 1:
            break
        if gcd(m, chunk_prod) == 1:
            continue
        for p in primes:
            while m % p == 0:
                out.append(p)
                m //= p
            if m == 1:
                break
    if m == 1:
        return
    # Every value on the stack is coprime to all primes below 1000
    # (true of m, and inherited by square roots and rho splits), so a
    # stack value below 10^6 cannot be composite: it is prime.
    stack = [m]
    while stack:
        m = stack.pop()
        if m < 1000000:
            out.append(m)
            continue
        # Perfect square fast path (prime squares are a named trap and
        # rho would need about sqrt(p) steps on p^2).
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if is_prime(m):
            out.append(m)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def factor_line(n, cache):
    line = cache.get(n)
    if line is None:
        factors = []
        _factor_into(n, factors)
        factors.sort()
        line = " ".join(map(str, factors))
        cache[n] = line
    return line


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = [factor_line(x, cache) for x in nums[1:1 + count]]
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Local sample check: read stdin, print the answers.
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
