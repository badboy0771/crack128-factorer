"""Fastest Python factorer for batches of up to 128 integers below 2^62.

Pipeline per number:
  1. One gcd against the primorial of the primes below 1000 strips every
     small prime factor (the gcd itself tells us which ones to divide out).
  2. Deterministic Miller-Rabin: small proven base sets below their
     thresholds, the seven bases that decide every integer below 2^64
     above them.
  3. Composites go to Pollard-Brent rho (unrolled inner loops, the batch
     product reduced only every 8 steps, a gcd every 64 steps), with a
     Pollard p-1 stage in between: rho first runs a bounded budget, then
     pow(2, lcm(1..2000), n) catches factors whose p-1 is 2000-smooth,
     rho resumes, and a second p-1 stage extends the bound to 10000
     before rho finishes the job.  The p-1 exponentiations run in C via
     the built-in modular pow, so they are cheap next to Python-level
     rho iterations on the hardest semiprimes.

Reads /input/<id>.in and writes /output/<id>.out when the grader's
input directory is present; otherwise reads stdin and writes stdout
(the public sample mode).  Fully deterministic: same input, same bytes.
"""
import os
import sys
from math import cbrt, gcd, isqrt

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
# Product of the primes below 1000.
P1000 = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
# lcm(1..2000): the Pollard p-1 stage-1 exponent for bound 2000.
E2000 = 0x29cc98f1d1fbce21a00e13ac869ef78b6a4b32f0b371ea76dde82725a850ddd0bbdb685b0958fd0a73c26f1c9831d4f6076216deab73d583ce51fe81211dbede765b6a3d624680e19cb123b58584f190ea85b0e4ea8cc33c11192ff3e2ef726ca135307e6e6fb3b3b44ec3eaea990eb4ba036149aabb72915304d4755161dd21b03198bc05d0b916de7a8c687328f07842fcaaab61af9a1d966b7d0b815d50ca3d560ced8259bb0dfde9c908d005b9dd4e5d9275052296d8c14c753cabbf52769242c2de26043e2c544e72862409c10a26c5f8bf19d93347099741b6bd43677ae51c73f18f509c613d574d168628e8a6ae2e49c797086aec2576833eee8655cd61bad27a55245fa436c63095cab87bf4afabc56c422563953f28f2cfa0e432da15780355bfc5a098ae55bb7d5becb4256005afe4fb4a96293d8e91342a17b34ffa12532ca6356ffde7dd57f6cba0a64d2f8f9752e2c4a5d24cab886f36a1318648054f2cb3ce5400
# lcm(1..10000) // lcm(1..2000): extends stage 1 from bound 2000 to 10000
# by raising the stage-1 residue to this power instead of starting over.
ERATIO = 0x1db2f948833a59ae95b17256b42f3806a8a29d48afa545b42a68e2ce48652835847000ad9d6a62cb25a336c17e066d10df4c9122580011992c29bb804f549dc5abc096342f88de1993de0aeed01b473df8a8247b4d1c3daf9c4bb9053f0c1e58b42f962e5b042c0a7be246e0f4003606e82b256f49a28cedceeee6cdb9426d648fabc28acb97c16833929dbb227b98d1efe79beb724b2a0f6915d0df83694bd01b0c2db23b0f6dc1fe25abafb24a246be7c4b35352b3a77242be6bca2a718bc9f5e813df1e6111437293f60192491b464f57b0b7d5050314b6215db1e3da3cbb1e3a49db670c6174cc6f4f2dfe60cd5754e5aa98a8f40e522d539261340f236a4dc322863abc7e99852c7a19e7cb66a3997c4917d226e1f34a3d78cc0a9fb273bb7164aeece40dfc711bdd35c3e206185ae3a6d32adb3fe720050c7df3ad8c2f06deb82ab7e82bda193b3fc0a50c011147df0c685b135f1c46e166f76607d4d87ea4af83d8a22b23a6bf8184a1eccf47ab31e08bc26d465e627435f9a633f5ef89353d6253cf5d8bed16195bb778af976c1279227f0e80917476865a15de51d6380ddbc5923cb3961fc36a9d76cbba8623c47bc47c18264f5deb546b6be989ed7448d38f0264470bd9c40eccd52065052144ee5ea92cd8a8807d54d6f96bd3350ba11e331e6fc96c6271e3488957c413f0dcf0add88b0f87eb6837721ad53e054079aa3915367a9b71bc1a440104c490508dcde2df2a7629fe6f129599906ff8844bc6cf071baae03788f2477af410a49219227e9517c2406b0ba9969b6af8763028952275075ac2d8cf7a0185f4b90bf511141479bd3709cff418178d68e48c388e4581ec80f946cf8d59a55311bbbb2e7c9ea267a6553ebc88b096614df7a6c796938f65e7f138157b7060508c77dab754aa13d94129c4533c57427855f4ecf90836a17b87d94dac0293f928a32868f37d6e31ba41b682629dc12f64a089a698b314716d8c03ee99f4145b986036247b9362d81d0916a29f1bb22466358963dd346c41964cb1a3a147f7c6f5d019e13190a67fd3cff0f435337981c797870aa9816a8ede1796ec840fc03cfb5d6ac9abe123160607ac3f0bf391b9a599536a5728f365a735a422ca961698ab45b79809e7f68eea1c2c378ddf703ad24d5fc8f6f009a61ed145e61bacf7cb416d10fe0336b101d88afbdc930329f86796ad59152649689ff86dce673577db8fb9c033c6513fb38ec219f13384ab81cee8f0453e07a18fde7d5a028330260fdefc9ae70daab152d3f3eb9dfa125f06b100a7f09be8a2d57ad55ec3a1cebeb0acceffd1754dcb93398ea1e5366d001e282bf7c6f02ec2babd22b45774ad93ceba3ac9bc71d9f12f45ef7c9a518fb879a7ca9e3bf489f1fc60617bd93b87cbb9e5a1ec8a0435c1ff04660a1a62a7808998fb452975b138de8ba3318540baa845fd3af1b85ff6c35621e620c3975c9f5bad30911223bcecc8f57f7e53154b813205f62b61f098f5897de30bab4d243f0a504955d439bac2d5f2f3dbf0da3e5f9c0969bc7bb23d62ddc7e1e7fa49c8b89ed83bc8d4af0e9622acad1f6751d098409e233f503f309c4dfc6a9cf8e029ad479963cc473ac4617fe1def5b9ba86d2e9c06d0d8e4a60bd7eea3791b9ada153dec0ef668f7037713b80d034269ec2948f9f54965eb09ef3374e2f2fd1f6413ac93881122f08fb507ca61ffaf83e6a24021ea66309aa2f932a2e8657440f5bf9ff2b9fc937ee5edcd0560194dafd2f6486ea6441a57ab32469a08d548cfe743a19bdd3ed270116e6e5a30b0bd4435a4920133aa455690b597c068ac53382a665f607c8c626bc2bea835e245c0965a67e5f40c1ef59de73e781f8ce3bf9713dfd621fa2e546f01773cc0db11a7d03d608378a2f8f735ff4f2fda4d80731692b4aca2a9e9cdb77d7dea8c9540dcd7aa9153025f69de4c1ed3b38862a7be310f21f99b5cb9404cba3b3ecfb2e400216142641b2847aa54f6219d25b088e32c683e87d8020800f7ab61b8841328
MAGIC = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62.

    Below each threshold the listed bases are proven to decide primality
    (the thresholds are the smallest strong pseudoprimes to those base
    sets, so the comparisons must stay strict).  Above the last one the
    seven MAGIC bases decide every integer below 2^64.  Callers only
    pass n >= 10^6 with no prime factor below 1000, but the a >= n guard
    keeps the test correct for small n too: a base that is a multiple of
    n would otherwise read as a witness against a prime.
    """
    if n < 3474749660383:
        if n < 4759123141:
            if n < 3215031751:
                if n < 25326001:
                    if n < 1373653:
                        bases = (2, 3) if n >= 2047 else (2,)
                    else:
                        bases = (2, 3, 5)
                else:
                    bases = (2, 3, 5, 7)
            else:
                bases = (2, 7, 61)
        elif n < 2152302898747:
            bases = (2, 3, 5, 7, 11)
        else:
            bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = MAGIC
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def rho_blocks(n, y, r, rmax, c):
    """Pollard-Brent rho, run in doubling blocks up to block size rmax.

    Each block snapshots x, advances y by r cheap steps (no product),
    then steps r more while accumulating q = prod(x - y) over batches
    of 64, taking one gcd per batch.  q is reduced mod n only every 8
    steps: the unreduced product of 8 differences is still small, and
    skipping 7 of 8 modular reductions is the single biggest saving in
    the inner loop.  Both loops are unrolled for the same reason.

    Returns (g, y, r, c): g is a nontrivial factor of n, or None when
    the block budget ran out, in which case (y, r, c) is the state to
    resume from.  If a batch gcd comes back as n itself, the batch is
    replayed step by step; if even that yields n (both factors collided
    on the same step), the polynomial is changed and the search restarts
    inside the same budget, so a returned g is never 1 or n.
    """
    while r <= rmax:
        x = y
        i = r
        while i >= 8:
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            i -= 8
        while i > 0:
            y = (y * y + c) % n
            i -= 1
        k = 0
        g = 1
        while k < r and g == 1:
            ys = y
            lim = 64 if 64 < r - k else r - k
            q = 1
            i = lim
            while i >= 16:
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                y = (y * y + c) % n
                q *= x - y
                q %= n
                i -= 16
            while i > 0:
                y = (y * y + c) % n
                q = q * (x - y) % n
                i -= 1
            g = gcd(q, n)
            k += 64
        r <<= 1
        if g > 1:
            if g == n:
                while True:
                    ys = (ys * ys + c) % n
                    g = gcd(x - ys, n)
                    if g > 1:
                        break
                if g == n:
                    y, r, c = 3, 1, c + 1
                    continue
            return g, y, r, c
    return None, y, r, c


def split(n):
    """Return a nontrivial factor of the composite n.

    Staged so the expensive stages only run on numbers that need them:
    a bounded rho budget first (it settles every factor up to about
    2^22, which is most composites), then Pollard p-1 at bound 2000,
    then rho resumed to a larger budget, then p-1 extended to bound
    10000, then rho to completion.  A composite that survives the first
    budget has a large smallest factor, and for those the p-1 stages --
    two C-level modular exponentiations -- succeed often enough (a
    factor p falls out whenever p - 1 is smooth at the bound) to pay
    for themselves many times over.
    """
    g, y, r, c = rho_blocks(n, 2, 1, 1024, 1)
    if g:
        return g
    a = pow(2, E2000, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    g, y, r, c = rho_blocks(n, y, r, 8192, c)
    if g:
        return g
    g = gcd(pow(a, ERATIO, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        # Both factors are 10000-smooth in p - 1; a different base at
        # the smaller bound usually separates them.
        g = gcd(pow(3, E2000, n) - 1, n)
        if 1 < g < n:
            return g
    g, y, r, c = rho_blocks(n, y, r, 1 << 62, c)
    return g


def factor_line(x):
    """Prime factors of x in non-decreasing order, space separated."""
    n = x
    out = []
    gg = gcd(n, P1000)
    if gg > 1:
        # gg is the squarefree kernel of n's small factors.  Walk the
        # primes only while p^2 <= gg, shrinking gg as factors are
        # found; a leftover gg > 1 at the end is itself prime.
        for p in PRIMES:
            if p * p > gg:
                if gg > 1:
                    while n % gg == 0:
                        out.append(gg)
                        n //= gg
                break
            if gg % p == 0:
                gg //= p
                while n % p == 0:
                    out.append(p)
                    n //= p
                if gg == 1:
                    break
    if n > 1:
        stack = [n]
        while stack:
            n = stack.pop()
            # No prime factor below 1000 remains, so below 1009^2 the
            # remainder cannot be composite.
            if n < 1000000 or is_prime(n):
                out.append(n)
                continue
            r = isqrt(n)
            if r * r == n:
                stack.append(r)
                stack.append(r)
                continue
            # Cube check via float cube root, verified exactly; the
            # float value is within a couple of units at this size.
            r = int(cbrt(n))
            for cand in (r - 1, r, r + 1, r + 2):
                if cand > 1 and cand * cand * cand == n:
                    stack.append(cand)
                    stack.append(cand)
                    stack.append(cand)
                    break
            else:
                d = split(n)
                stack.append(d)
                stack.append(n // d)
    out.sort()
    return " ".join(map(str, out))


def solve(data):
    """Factor every integer in the input bytes; return output bytes.

    The first integer is the count N; the same X may repeat, so lines
    are cached by value.
    """
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    names = []
    try:
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        # Grader mode: one case in /input/<id>.in, answer to the
        # matching /output/<id>.out, written directly (no temp file)
        # and made world-readable for the grader user.
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_path = "/output/" + name[:-3] + ".out"
        with open(out_path, "wb") as fh:
            fh.write(result)
        os.chmod(out_path, 0o644)
    else:
        # Sample mode: stdin to stdout.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


main()
