"""Factor up to 128 integers below 2**62 into primes, fast.

Pipeline per distinct input: strip prime factors below 1000 (one gcd
against their product says whether any exist, and the gcd itself names
them), then classify what is left -- a perfect square splits by its
root, a deterministic Miller-Rabin test recognises primes, and the
remaining composites go to Pollard-Brent rho.

Rho runs in two stages.  First each composite gets a short individual
Brent walk, which clears the easy ones.  The survivors are hard, so
they are walked together: one Brent sequence modulo the product of
their moduli (merged with CRT from where each individual walk stopped)
projects onto a Brent walk modulo each survivor, and a batched gcd
against the product reports a factor for whichever survivor's walk
collides.  Resolved survivors drop out and the modulus shrinks, so
the shared walk costs far less than walking each hard number alone.
Everything is deterministic: fixed polynomial, fixed start.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(2, limit) if sieve[i]]


_SMALL = _primes_below(1000)
_PRIMORIAL = prod(_SMALL)

# Deterministic Miller-Rabin bases.  The seven Sinclair bases decide
# every n < 2**64; shorter prime-base sets decide the smaller ranges.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _brent_capped(n, cap_r, c=1):
    """Brent rho on composite n, phases r = 1, 2, 4, ... up to cap_r.

    Returns (factor, y, next_r): factor is a nontrivial divisor, or
    None if the cap was reached (y is then the walk position at a
    phase boundary, next_r the phase to resume with), or 0 if this
    polynomial failed on n and another c should be tried.
    """
    y = 2
    r = 1
    while r <= cap_r:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            step = r - k
            if step > 64:
                step = 64
            q = 1
            for _ in range(step):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g != 1:
                if g == n:
                    # Isolate the factor inside this segment.
                    g = 1
                    while g == 1:
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                    if g == n:
                        return 0, y, r
                return g, y, r
            k += 64
        r <<= 1
    return None, y, r


def _rho(n):
    """One nontrivial divisor of composite n, retrying polynomials."""
    c = 1
    while True:
        factor, _, _ = _brent_capped(n, 1 << 24, c)
        if factor:
            return factor
        c += 1


class _Job:
    """A composite still to split, and where its prime factors go."""

    __slots__ = ("m", "outs", "y", "r")

    def __init__(self, m, outs):
        self.m = m
        self.outs = outs  # list of factor lists to extend
        self.y = 2
        self.r = 1


_PRIME_CACHE = {}


def _classify(m, outs, pending):
    """m has no prime factor below 1000.  Record it if prime, split
    squares, otherwise queue it as a composite job."""
    while True:
        if m == 1:
            return
        if m < 1000000:
            # No factor below 1000, and a composite would need two.
            for out in outs:
                out.append(m)
            return
        root = isqrt(m)
        if root * root == m:
            _classify(root, outs, pending)
            m = root
            continue
        prime = _PRIME_CACHE.get(m)
        if prime is None:
            prime = _is_prime(m)
            _PRIME_CACHE[m] = prime
        if prime:
            for out in outs:
                out.append(m)
            return
        pending.append(_Job(m, outs))
        return


def _split(job, factor, pending):
    _classify(factor, job.outs, pending)
    _classify(job.m // factor, job.outs, pending)


def _batch_rho(jobs, pending):
    """Walk the hard jobs together modulo the product of their moduli.

    Jobs must be pairwise coprime and all be at the same Brent phase
    boundary (same r, polynomial x*x + 1); CRT merges their walk
    positions into one position modulo the product.
    """
    modulus = 1
    for job in jobs:
        modulus *= job.m
    y = 0
    for job in jobs:
        cofactor = modulus // job.m
        y += job.y * cofactor * pow(cofactor, -1, job.m)
    y %= modulus
    r = jobs[0].r
    c = 1
    while jobs:
        x = y
        for _ in range(r):
            y = (y * y + c) % modulus
        k = 0
        while k < r and jobs:
            ys = y
            step = r - k
            if step > 64:
                step = 64
            q = 1
            for _ in range(step):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            if g != 1:
                jobs = _batch_resolve(jobs, g, x, ys, step, c, pending)
                if jobs:
                    modulus = 1
                    for job in jobs:
                        modulus *= job.m
                    y %= modulus
                    x %= modulus
            k += 64
        r <<= 1
        if r > (1 << 24):
            # Should not happen for numbers in range; fall back to
            # individual walks with fresh polynomials.
            for job in jobs:
                _split(job, _rho(job.m), pending)
            return


def _batch_resolve(jobs, g, x, ys, step, c, pending):
    """A segment's batched gcd g > 1: split every job it touches and
    return the jobs it does not."""
    remaining = []
    for job in jobs:
        gi = gcd(g, job.m)
        if gi == 1:
            remaining.append(job)
            continue
        if gi == job.m:
            # Both prime factors divided differences in this segment
            # (or one difference was 0 mod m): replay it step by step.
            xi = x % job.m
            yi = ys % job.m
            gi = 1
            for _ in range(step):
                yi = (yi * yi + c) % job.m
                gi = gcd(xi - yi, job.m)
                if gi != 1:
                    break
            if gi == 1 or gi == job.m:
                _split(job, _rho(job.m), pending)
                continue
        _split(job, gi, pending)
    return remaining


def _resolve(pending):
    """Split every queued composite, round by round: sub-factors that
    are themselves composite queue up for the next round."""
    while pending:
        # Merge duplicate moduli so each is factored once.
        by_m = {}
        for job in pending:
            twin = by_m.get(job.m)
            if twin is None:
                by_m[job.m] = job
            else:
                twin.outs.extend(job.outs)
        jobs = list(by_m.values())
        pending = []

        if len(jobs) <= 2:
            for job in jobs:
                _split(job, _rho(job.m), pending)
            continue

        # Stage 1: a short individual walk clears the easy composites.
        hard = []
        for job in jobs:
            factor, y, r = _brent_capped(job.m, 128)
            if factor is None:
                job.y = y
                job.r = r
                hard.append(job)
            elif factor == 0:
                _split(job, _rho(job.m), pending)
            else:
                _split(job, factor, pending)

        # Stage 2: batch-walk the hard survivors in groups whose
        # moduli multiply to at most about 750 bits.  A survivor that
        # shares a factor with its group is split by that factor
        # instead (CRT needs coprime moduli).
        hard.sort(key=lambda job: -job.m)
        group = []
        group_bits = 0
        group_modulus = 1

        def flush():
            nonlocal group, group_bits, group_modulus
            if len(group) == 1:
                job = group[0]
                _split(job, _rho(job.m), pending)
            elif group:
                _batch_rho(group, pending)
            group = []
            group_bits = 0
            group_modulus = 1

        for job in hard:
            shared = gcd(job.m, group_modulus)
            if shared != 1:
                if shared < job.m:
                    _split(job, shared, pending)
                else:
                    _split(job, _rho(job.m), pending)
                continue
            bits = job.m.bit_length()
            if group and group_bits + bits > 750:
                flush()
                shared = gcd(job.m, group_modulus)
                if shared != 1:
                    if shared < job.m:
                        _split(job, shared, pending)
                    else:
                        _split(job, _rho(job.m), pending)
                    continue
            group.append(job)
            group_bits += bits
            group_modulus *= job.m
        flush()


def _factor_all(numbers):
    """Prime factor list per distinct input number."""
    results = {}
    pending = []
    for n in numbers:
        if n in results:
            continue
        factors = []
        results[n] = factors
        m = n
        g = gcd(m, _PRIMORIAL)
        if g != 1:
            # g's prime factors are exactly the distinct small prime
            # factors of m; scan for them in g (small) not in m, and
            # stop as soon as g is exhausted.
            for p in _SMALL:
                if g % p == 0:
                    while m % p == 0:
                        factors.append(p)
                        m //= p
                    g //= p
                    if g == 1:
                        break
        if m > 1:
            _classify(m, [factors], pending)
    _resolve(pending)
    for factors in results.values():
        factors.sort()
    return results


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    numbers = nums[1 : 1 + nums[0]]
    results = _factor_all(numbers)
    return "\n".join(" ".join(map(str, results[n])) for n in numbers) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    inputs = [name for name in names if name.endswith(".in")]
    if inputs:
        name = inputs[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
