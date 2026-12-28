import argparse
from itertools import combinations
from math import gcd, isqrt, prod

EXAMPLES = {
    42: (43, 397320, 1588072369, 29092),
    60: (61, 7327320, 36264622079449, 521137),
    78: (79, 3065102040, 18754131961009, 1065810),
    100: (107, 95483748360, 2357221556579827921, 951325),
}


def primes(a, b):
    return [p for p in range(max(a + 1, 2), b + 1)
            if all(p % j for j in range(2, isqrt(p) + 1))]


def valuation(x, p):
    assert x > 0
    e = 0
    while x % p == 0:
        e += 1
        x //= p
    return e


def parameters(r, b):
    s, t = 5 * r // 18, r // 3
    small = primes(2, s)
    U, V, W = primes(s, t), primes(t, r // 2), primes(r // 2, r)
    B = 8 * b * prod(small)
    Rb, L = 0, 1
    conditions = [(p*p, -p*B) for p in U] + [(p, (s-t)*B) for p in V]
    for q, residue in conditions:
        Rb += L * (((residue - Rb) * pow(L, -1, q)) % q)
        L *= q
    return s, t, small, U, V, W, B, Rb, L


def search(r):
    for b in primes(r, 2*r):
        s, t, small, U, V, W, B, Rb, L = parameters(r, b)
        squares = [(p, {x*x % p for x in range(1, p)}) for p in small+[b]]
        arcs = [(p, {((s-i)*B) % p for i in range(r-p, p)}) for p in W]
        u0 = max(1, (s*B + 1 - Rb)//L + 1)
        u0 += ((1-Rb)*pow(L, -1, 8) - u0) % 8
        tests = arcs + squares
        for u in range(u0, u0+8*300000, 8):
            C = Rb + L*u
            if (all(C % p in residues for p, residues in tests)
                    and all((C+p*B) % (p**3) != 0 for p in U)):
                return b, B, C, u
    raise ValueError(f"No example for r={r} in the finite search box")


def check(r, record):
    b, B, C, u = record
    s, t, small, U, V, W, step, Rb, L = parameters(r, b)
    assert b in primes(r, 2*r) and B == step and C == Rb + L*u
    assert C % 8 == 1 and gcd(B, C) == 1
    assert all(pow(C, (p-1)//2, p) == 1 for p in small+[b])
    d = [C+(i-s)*B for i in range(r)]
    assert min(d) > 1
    assert all(x % 8 == 1 for x in d)
    for p in U+V+W:
        hits = [(i, valuation(x, p)) for i, x in enumerate(d) if x % p == 0]
        if p in U:
            assert hits == [(s, 1), (s+p, 2), (s+2*p, 1)]
        elif p in V:
            assert [i for i, e in hits] == [t, t+p]
        else:
            assert len(hits) == 1
        if r == 60 and p in U+V:
            print(f"  p={p}: (index, valuation) = {hits}")
    ordinary = [i for i in range(r) if i not in (s, t)]
    pairs = 0
    for i, j in combinations(ordinary, 2):
        g = gcd(d[i], d[j])
        assert (j-i) % g == 0
        if g > 1:
            for p in primes(1, g):
                if g % p == 0:
                    assert not (valuation(d[i], p) % 2 and valuation(d[j], p) % 2)
        pairs += 1
    print(f"r={r}: all {pairs} ordinary pairs passed; step={B}, centre={C}")


def check_cube():
    def terms(j, k):
        return 1, 2*j+k, j*j+2*j*k, j*j*k
    assert tuple(x+4*y for x, y in zip(terms(0, 0), terms(15, 60))) == tuple(
        5*z for z in terms(30, 12))
    print("Cubic identity: exact coefficient check passed.")


def check_local_classes():
    count = 0
    for r in range(12, 65):
        for p in primes(3, r//2):
            for a in range(p*p):
                hits = list(range((-a) % p, r, p))
                ones = {i for i in hits if (a+i) % (p*p)}
                for removed in [set()] + [{i} for i in hits]:
                    if len(ones - removed) > 1:
                        continue
                    count += 1
                    assert 4*p > r
                    if 3*p <= r:
                        assert any((a+i+j*p) % (p*p) == 0
                                   for i in removed for j in (-3,-2,-1,1,2,3))
                    else:
                        assert removed or any((a+i) % (p*p) == 0 for i in hits)
    print(f"Section 11: {count} local cases passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description="Verify finite examples and local conditions for smooth runs.")
    parser.add_argument("--search", action="store_true", help="Regenerate all four examples before verification.")
    args = parser.parse_args()
    for r, record in EXAMPLES.items():
        if args.search:
            assert search(r) == record
        check(r, record)
    check_cube()
    check_local_classes()
