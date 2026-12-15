"""Factor up to 128 integers below 2^62 into primes, fast, pure stdlib.

Reads /input/<id>.in (line 1: N, then N integers) and writes the prime
factors of each, non-decreasing and space-separated, to /output/<id>.out.
With no /input batch present it reads stdin and writes stdout instead, so
the brief's sample can be piped through it locally.

Method, cheapest test first:
  1. One gcd against the primorial of the primes up to a bound chosen
     for the batch size (20000 for a full batch, less for a handful of
     numbers, where building the primorial would cost more than it
     saves; reduced modulo the product of the whole batch first)
     strips every small prime factor of every number in a single
     C-level gcd per number.
  2. A perfect-square check (isqrt) splits prime squares instantly.
  3. Deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases, with
     smaller proven base sets for smaller inputs) separates the primes.
  4. Pollard's rho with Brent's cycle search splits the remaining
     composites.  Several composites are packed into one rho loop modulo
     the product of their values (CRT packing): the polynomial step
     modulo the product is the step modulo each factor at once, so one
     Python loop advances several numbers at once.  All lanes share
     Brent's doubling schedule, so after a short first phase in groups
     of three the still-unsolved (hard) lanes can be regrouped in
     fours and continued from the same point in their sequences
     instead of restarting; the short phase keeps a hard lane from
     dragging medium lanes through tens of thousands of packed steps.
"""
import os
import sys
from math import gcd, isqrt, prod

def _primorial(bound):
    """Product of all primes <= bound, via a bytearray sieve.  The
    primes are multiplied in chunks and then pairwise (a product
    tree), which is far faster than one growing product for the
    larger bounds."""
    bs = bytearray(b"\x01") * (bound + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * ((bound - i * i) // i + 1)
    primes = [i for i in range(bound + 1) if bs[i]]
    parts = [prod(primes[i:i + 64]) for i in range(0, len(primes), 64)]
    while len(parts) > 1:
        parts = [parts[i] * parts[i + 1] if i + 1 < len(parts)
                 else parts[i] for i in range(0, len(parts), 2)]
    return parts[0]


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.  n is odd, > 2, and has
    no prime factor <= the primorial bound (the caller stripped
    those), except when called on the small-factor gcd itself, whose
    factors are <= that bound;
    both cases are handled because the base sets below are proven for
    every n in their range, small factors or not."""
    if n < 4294967296:  # < 2^32: bases 2, 7, 61 decide
        bases = (2, 7, 61)
    elif n < 341550071728321:  # first seven primes decide
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:  # Sinclair's seven bases decide below 2^64
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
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


def _crt_pack(values, residues):
    """Return (M, Y) with M = prod(values) and Y == residues[i] (mod
    values[i]) for each i.  The values are pairwise coprime here only
    when the lanes share no factor; lanes may share a prime factor in
    principle (e.g. two copies of p*q and p*r), so this uses the
    general Garner/CRT merge for possibly non-coprime moduli and
    returns None when the residues disagree modulo a common factor
    (they cannot for residues coming from one packed sequence, but a
    fresh pack of independent lanes uses identical residues 2 and the
    same polynomial, so they agree)."""
    M = values[0]
    Y = residues[0] % M
    for v, r in zip(values[1:], residues[1:]):
        r %= v
        g = gcd(M, v)
        if (r - Y) % g:
            return None
        # Solve Y + M*t == r (mod v).
        lcm = M // g * v
        if v // g == 1:
            M = lcm
            Y %= M
            continue
        t = ((r - Y) // g * pow(M // g, -1, v // g)) % (v // g)
        Y = (Y + M * t) % lcm
        M = lcm
    return M, Y


class Lane:
    """One composite piece still to split: value m belonging to origin
    index `origin`; y is its current rho sequence value, x the Brent
    anchor for the current phase, c the polynomial constant."""

    __slots__ = ("m", "origin", "y", "x", "c")

    def __init__(self, m, origin, y=2, c=1):
        self.m = m
        self.origin = origin
        self.y = y
        self.x = y
        self.c = c


def _backtrack(lane, y_start, steps):
    """A packed block's gcd hit lane.m itself; step the lane alone from
    y_start (at most `steps` steps) to isolate a proper factor.
    Returns the factor, or None if the collision is genuinely modulo
    the whole lane value (retry with another polynomial)."""
    m, x, c = lane.m, lane.x, lane.c
    y = y_start
    for _ in range(steps):
        y = (y * y + c) % m
        g = gcd(x - y, m)
        if g == m:
            return None
        if g > 1:
            lane.y = y
            return g
    return None


def rho_phase(lanes, r_start, r_limit, solved):
    """Run Brent's rho on a group of lanes packed modulo their product,
    for phases r = r_start, 2*r_start, ... while r < r_limit (r_limit
    None means run to completion).  Appends (lane, factor) to `solved`
    for each lane split, and returns the lanes still unsolved, each
    with y/x updated so a later phase can continue its sequence.
    Lanes that need a fresh polynomial are returned with c bumped and
    y reset, flagged by x == y and r_start reset by the caller via
    the `restart` attribute convention: they come back in the second
    return list."""
    restart = []
    if not lanes:
        return lanes, restart
    # Pack the lanes.  All lanes in a group share c (1, except restarts
    # which are run singly), so one polynomial serves every lane.
    c = lanes[0].c
    packed = _crt_pack([ln.m for ln in lanes], [ln.y for ln in lanes])
    if packed is None:  # residues disagree: run lanes one by one
        rest = []
        for ln in lanes:
            r, rs = rho_phase([ln], r_start, r_limit, solved)
            rest += r
            restart += rs
        return rest, restart
    M, y = packed
    x = y  # anchor is reset at every phase boundary below
    r = r_start
    while lanes and (r_limit is None or r < r_limit):
        x = y
        for ln in lanes:
            ln.x = x % ln.m
        # Advance r steps in blocks of at most 64, one gcd per block.
        done = 0
        while done < r and lanes:
            block = 64 if r - done > 64 else r - done
            y_start = y
            q = 1
            steps = block
            while steps >= 8:
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                y = (y * y + c) % M
                q = q * (x - y) % M
                steps -= 8
            while steps:
                y = (y * y + c) % M
                q = q * (x - y) % M
                steps -= 1
            done += block
            if gcd(q, M) == 1:
                continue
            # At least one lane found a factor in this block.
            still = []
            for ln in lanes:
                g = gcd(q, ln.m)
                if g == 1:
                    ln.y = y % ln.m
                    still.append(ln)
                elif g < ln.m:
                    ln.y = y % ln.m
                    solved.append((ln, g))
                else:
                    ln.y = y % ln.m
                    f = _backtrack(ln, y_start % ln.m, block)
                    if f is None:
                        ln.c += 1
                        ln.y = 2
                        ln.x = 2
                        restart.append(ln)
                    else:
                        solved.append((ln, f))
            lanes = still
            if lanes:
                # Repack the survivors at their current residues; the
                # anchor residues are the old anchor reduced per lane.
                packed = _crt_pack([ln.m for ln in lanes],
                                     [ln.y for ln in lanes])
                if packed is None:
                    rest, rs = [], []
                    for ln in lanes:
                        a, b = rho_phase([ln], r, r_limit, solved)
                        rest += a
                        rs += b
                    return rest, restart + rs
                M, y = packed
                packed_x = _crt_pack([ln.m for ln in lanes],
                                       [ln.x for ln in lanes])
                x = packed_x[1] if packed_x else y
        r <<= 1
        if r > 1 << 22:  # far past any expected collision: new polynomial
            for ln in lanes:
                ln.y = y % ln.m
                ln.c += 1
                ln.y = 2
                ln.x = 2
                restart.append(ln)
            return [], restart
    for ln in lanes:
        ln.y = y % ln.m
        ln.x = ln.y
    return lanes, restart


def factor_batch(numbers):
    """Return a list of sorted prime-factor lists, one per input."""
    results = [[] for _ in numbers]
    # Deduplicate: the same X may appear more than once.
    uniq = {}
    for i, x in enumerate(numbers):
        uniq.setdefault(x, []).append(i)
    values = list(uniq)
    origins = list(range(len(values)))  # index into `values`
    found = [[] for _ in values]  # prime factors per unique value

    # Phase 1: strip small prime factors with one primorial gcd each.
    # The bound grows with the batch: building the primorial is a
    # fixed cost the whole batch shares.
    bound = 20000 if len(values) >= 40 else 5000 if len(values) >= 12 else 1000
    primorial = _primorial(bound)
    if len(values) > 1:
        # Reduce the primorial modulo the batch product once, so each
        # per-number gcd works on a batch-sized integer instead of the
        # full primorial.
        primorial %= prod(values)
    pieces = []  # (m, origin) with no prime factor <= bound, m > 1
    for origin, x in zip(origins, values):
        g = gcd(x, primorial)
        m = x
        if g > 1:
            # g is the product of the distinct small primes dividing x.
            # Factor g itself (its factors are <= bound, so this is
            # quick) and divide each prime out of x with multiplicity.
            for p in _factor_small(g):
                while m % p == 0:
                    m //= p
                    found[origin].append(p)
        if m > 1:
            pieces.append((m, origin))

    # Phase 2/3: classify pieces; queue composites for rho.  Splitting
    # a composite feeds its halves back through classification.
    lanes = []

    def classify(m, origin):
        while True:
            if m == 1:
                return
            if m < bound * bound:
                # No factor <= bound and m < bound^2: m is prime.
                found[origin].append(m)
                return
            r = isqrt(m)
            if r * r == m:
                # Split the square; classify the root (twice over).
                # The root has no small factor either.  Recurse once
                # for one copy and loop for the other via a stack.
                stack.append((r, origin))
                m = r
                continue
            if is_prime(m):
                found[origin].append(m)
                return
            lanes.append(Lane(m, origin))
            return

    stack = list(pieces)
    while stack:
        m, origin = stack.pop()
        classify(m, origin)

    # Rho: first a short phase in groups of three to clear the medium
    # composites, then regroup the hard survivors in fours and run to
    # completion, continuing their sequences from the same schedule
    # point.  Solved lanes split into halves that re-enter classify.
    r_start = 1
    group_size = 3
    while lanes:
        solved = []
        rest = []
        restart = []
        # Largest first: similar sizes tend to need similar work.
        lanes.sort(key=lambda ln: ln.m, reverse=True)
        if r_start == 1:
            r_limit = 512  # phases r = 1 .. 256, about 511 steps
        else:
            r_limit = None
        for i in range(0, len(lanes), group_size):
            group = lanes[i:i + group_size]
            a, b = rho_phase(group, r_start, r_limit, solved)
            rest += a
            restart += b
        lanes = []
        for ln, f in solved:
            stack.append((f, ln.origin))
            stack.append((ln.m // f, ln.origin))
        while stack:
            m, origin = stack.pop()
            classify(m, origin)
        # Restarts run singly from r = 1 with their new polynomial;
        # survivors of the capped phase continue in fours.
        lanes.extend(rest)
        if restart:
            solved = []
            for ln in restart:
                a, b = rho_phase([ln], 1, None, solved)
                lanes.extend(a)
                # A second failure is vanishingly unlikely; loop the
                # same way by putting it back on the restart list.
                restart = b
                while restart:
                    ln = restart.pop()
                    a, b = rho_phase([ln], 1, None, solved)
                    lanes.extend(a)
                    restart.extend(b)
            for ln, f in solved:
                stack.append((f, ln.origin))
                stack.append((ln.m // f, ln.origin))
            while stack:
                m, origin = stack.pop()
                classify(m, origin)
        if r_start == 1:
            r_start = 512
            group_size = 4
        else:
            # rho_phase ran to completion, so `lanes` here can only
            # hold pieces classify() just queued; run them from r = 1
            # in groups of three again.
            r_start = 1
            group_size = 3

    for origin, x in enumerate(values):
        line = " ".join(map(str, sorted(found[origin])))
        for i in uniq[x]:
            results[i] = line
    return results


def _factor_small(g):
    """Prime factors (with multiplicity, though g is squarefree here)
    of g, all of whose prime factors are <= the primorial bound.
    Trial division by the primes up to 100 first -- most small-factor
    gcds are settled there -- then Miller-Rabin / a short individual
    rho for the rest, whose smallest factor is at most the bound so
    rho needs only about sqrt(bound) steps."""
    out = []
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
              53, 59, 61, 67, 71, 73, 79, 83, 89, 97):
        while g % p == 0:
            g //= p
            out.append(p)
        if g == 1:
            return out
    # Remaining g: prime, a prime power, or a product of primes in
    # (100, bound].  Reuse the general machinery on this one value by
    # classifying it directly.
    stack = [g]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(m):
            out.append(m)
            continue
        lane = Lane(m, -1)
        solved = []
        rest, restart = rho_phase([lane], 1, None, solved)
        while restart:
            ln = restart.pop()
            a, b = rho_phase([ln], 1, None, solved)
            restart.extend(b)
        for ln, f in solved:
            stack.append(f)
            stack.append(ln.m // f)
    return out


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        numbers = list(map(int, data[1:1 + int(data[0])]))
        out = "\n".join(factor_batch(numbers)) + "\n"
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(out)
    else:
        data = sys.stdin.buffer.read().split()
        if not data:
            return
        numbers = list(map(int, data[1:1 + int(data[0])]))
        sys.stdout.write("\n".join(factor_batch(numbers)) + "\n")


if __name__ == "__main__":
    main()
