import os
from math import gcd, isqrt

# Primorial chunks: product of the primes in each tuple, kept under 2^62 so
# one C-level gcd tests a whole block of small primes at once.
CHUNKS = (
    (614889782588491410, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)),
    (3749562977351496827, (53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
    (4343678784233766587, (101, 103, 107, 109, 113, 127, 131, 137, 139)),
    (538945254996352681, (149, 151, 157, 163, 167, 173, 179, 181)),
    (3534749459194562711, (191, 193, 197, 199, 211, 223, 227, 229)),
    (13420567, (233, 239, 241)),
)


def is_prime(n):
    # Deterministic Miller-Rabin. Base sets are the proven ones for each
    # size band; the last set decides every n < 2^64. Callers guarantee n
    # has no prime factor <= 241 (or is a rho subpart, whose prime factors
    # are all > 241), so no base is a multiple of n.
    if n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def batch_split(active):
    """One proper factor for each composite in `active`.

    Brent's Pollard rho run once modulo the product of all active numbers:
    the same polynomial sequence reduced modulo each prime factor, so one
    Python loop serves every number. A block gcd against the product
    reveals whichever numbers collided in that block; solved numbers drop
    out and the modulus shrinks, so a lone hard semiprime ends up running
    at plain single-number cost while equally hard numbers share the loop.
    """
    res = {}
    active = list(active)
    c = 1
    while active:
        mod = 1
        for n in active:
            mod *= n
        y = 2
        r = 1
        restart = False
        while active and not restart:
            x = y
            for _ in range(r):
                y = (y * y + c) % mod
            k = 0
            while k < r and active:
                ys = y
                q = 1
                lim = r - k
                if lim > 32:
                    lim = 32
                for _ in range(lim):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                k += lim
                if gcd(q, mod) == 1:
                    continue
                # gcd(q, n) already separates most collided numbers. Only
                # a number dividing q whole needs the block backtracked
                # step by step to split its two factors apart.
                found = {}
                stuck = []
                for n in active:
                    f = gcd(q, n)
                    if 1 < f < n:
                        found[n] = f
                    elif f == n:
                        stuck.append(n)
                if stuck:
                    still = []
                    for n in stuck:
                        yy = ys
                        got = None
                        for _ in range(lim):
                            yy = (yy * yy + c) % mod
                            f = gcd(x - yy, n)
                            if 1 < f < n:
                                got = f
                                break
                        if got is None:
                            still.append(n)
                        else:
                            found[n] = got
                    stuck = still
                # A number still stuck collided modulo itself: this
                # polynomial is useless for it. Set it aside for a fresh
                # polynomial.
                for n, f in found.items():
                    res[n] = f
                    active.remove(n)
                if stuck:
                    for n in stuck:
                        active.remove(n)
                    if active:
                        sub = batch_split(active)
                        res.update(sub)
                    active = stuck
                    restart = True
                    break
                if active:
                    mod = 1
                    for n in active:
                        mod *= n
                    y %= mod
                    x %= mod
            r <<= 1
            if r > 1 << 20:
                restart = True
        c += 2
    return res


def factor_all(nums):
    # Strip small factors, certify primes, collect the composite remainders
    # across the whole test so the rho loop is shared between them.
    roots = {}
    pending = set()
    for n in nums:
        if n in roots:
            continue
        small = []
        m = n
        for chunk, primes in CHUNKS:
            if m == 1:
                break
            if gcd(m, chunk) > 1:
                for p in primes:
                    while m % p == 0:
                        small.append(p)
                        m //= p
                    if m == 1:
                        break
        roots[n] = (small, m)
        if m > 1 and not is_prime(m):
            pending.add(m)
    prime = set()
    split = {}
    while pending:
        todo = []
        for v in pending:
            t = isqrt(v)
            if t * t == v:
                split[v] = t
            else:
                todo.append(v)
        if todo:
            # Groups of ten: large enough to share the rho loop, small
            # enough that the product modulus stays cheap to reduce.
            todo.sort(reverse=True)
            for i in range(0, len(todo), 10):
                split.update(batch_split(todo[i:i + 10]))
        nxt = set()
        for v in pending:
            f = split[v]
            for part in (f, v // f):
                if part > 1 and part not in split and part not in prime:
                    if is_prime(part):
                        prime.add(part)
                    else:
                        nxt.add(part)
        pending = nxt
    memo = {}

    def expand(v):
        got = memo.get(v)
        if got is None:
            if v in split:
                f = split[v]
                got = expand(f) + expand(v // f)
            else:
                got = [v]
            memo[v] = got
        return got

    out = {}
    for n, (small, m) in roots.items():
        fac = small + (expand(m) if m > 1 else [])
        fac.sort()
        out[n] = " ".join(map(str, fac))
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(tok) for tok in data[1:1 + int(data[0])]]
    ans = factor_all(nums)
    text = "\n".join(ans[n] for n in nums) + "\n"
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(text)


main()
