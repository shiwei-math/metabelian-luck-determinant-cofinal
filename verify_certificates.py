"""Exact finite tests for determinant cluster sets on cofinal chains.

Python 3.10+; standard library only. Integers, rational numbers, and
polynomials modulo cyclotomic polynomials are used throughout.
"""
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, gcd, prod

if not __debug__:
    print("OPT: assertions disabled, refusing to certify", file=sys.stderr)
    sys.exit(1)

CASES = (
    "SECTIONS", "LOCALIZATION", "REFINEMENT", "BAD-PRIME", "CYCLE",
    "WALKS", "CANCELLATION", "TWISTS", "HEISENBERG", "SINGULAR",
)

def det(rows):
    """Integer Bareiss elimination, including pivoting and exact-division checks."""
    n = len(rows)
    a = [list(row) for row in rows]
    if n == 0:
        return 1
    prev = sign = 1
    for k in range(n - 1):
        pivot_row = next((i for i in range(k, n) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            z = a[i][k]
            for j in range(k + 1, n):
                q, r = divmod(pivot * a[i][j] - z * a[k][j], prev)
                assert r == 0
                a[i][j] = q
            a[i][k] = 0
        prev = pivot
    return sign * a[-1][-1]


def sections():
    """Two boundary choices: the offset inverse and the full Gram matrix."""
    assert F(4**2, 3**2 * 2) == F(8, 9) < 1
    count = 0
    for n in range(1, 6):
        for w in product((-2, 1, 3), repeat=n):
            # Offset matrix for Q=1. Check both products with its proposed inverse.
            a = [[-w[i]*(j == i) + (j == i+1) for j in range(n)] for i in range(n)]
            inv = [[F(-1, prod(w[i:j+1])) if i <= j else 0
                    for j in range(n)] for i in range(n)]
            for left, right in ((a, inv), (inv, a)):
                for i, row in enumerate(left):
                    for j in range(n):
                        assert sum(x*right[k][j] for k, x in enumerate(row)) == (i == j)
            # Full output has one extra row. Include zeros of the Q layer.
            q = tuple((i % 4) - 1 for i in range(n))
            columns = [[q[i]*(i == j) - w[i]*(i+1 == j) for j in range(n+1)]
                       for i in range(n)]
            gram = [[sum(x*y for x, y in zip(a, b)) for b in columns] for a in columns]
            assert det(gram) == sum((prod(q[:j])*prod(w[j:]))**2 for j in range(n+1))
            count += 1
    assert count == 363
    return "363 offset inverses and Gram determinants, squared moment bound=8/9"


# (M, N, p, expected cardinality of localized base, no-hit count).
# Includes non-squarefree moduli, p dividing N, and nonzero old components.
PARAMETERS = (
    (2, 1, 3, 4, 0),
    (4, 1, 3, 16, 6),
    (5, 1, 3, 125, 64),
    (8, 1, 3, 64, 42),
    (10, 1, 3, 500, 364),
    (4, 2, 3, 256, 36),
    (2, 3, 3, 256, 0),
    (3, 1, 5, 243, 32),
    (6, 1, 5, 3888, 1562),
)


def add(a, b, m):
    return tuple((x + y) % m for x, y in zip(a, b, strict=True))


def rot(a, j=1):
    j %= len(a)
    return a[-j:] + a[:-j]


def step(a, m):
    return add(a, rot(a), m)


@lru_cache(None)
def projection(m, n):
    """In (Z/m)[X]/(X^n-1) take the idempotent stable power of 1+X.
    Its image is the localization. Its transpose has the same image
    since 1+X^{-1} = X^{-1}(1+X). Thus dual strings have the same set.
    """
    first = {}
    a = (1,) + (0,) * (n - 1)
    while a not in first:
        first[a] = len(first)
        a = step(a, m)
    entry = first[a]
    order = len(first) - entry
    k = ((entry + order - 1) // order) * order
    e = list(first)[k]
    assert module_map(e, e, m) == e
    return e, order


def module_map(a, e, m):
    n = len(e)
    return tuple(sum(c * e[(j-i) % n] for i, c in enumerate(a)) % m
                 for j in range(n))


@lru_cache(None)
def base(m, n):
    e, order = projection(m, n)
    span = {(0,) * n}
    for i in range(n):
        v = rot(e, i)
        if v not in span:
            multiples = [tuple(j*x % m for x in v) for j in range(m)]
            span = {add(a, b, m) for a in span for b in multiples}
    assert {step(a, m) for a in span} == span
    assert {rot(a) for a in span} == span
    assert {module_map(a, e, m) for a in span} == span
    assert order > 0
    return frozenset(span)


def avoid(q, p, old_is_zero):
    """Nonzero p-tuples in an abelian group of size q with prescribed sum."""
    num = (q-1)**p + (-1)**p * (q-1 if old_is_zero else -1)
    z, r = divmod(num, q)
    assert r == 0
    assert p*q**(p-2) - comb(p, 2)*q**(p-3) <= q**(p-1)-z <= p*q**(p-2)
    return z


def localization():
    counts = []
    for m, n, p, expected, alive in PARAMETERS:
        data = base(m, n*p)
        old = base(m, n)
        assert gcd(m, p) == 1 and p % 2 == 1
        assert len(data) == expected == len(old)*m**(n*(p-1))
        fibres = Counter()
        survivors = Counter()
        inv = pow(p, -1, m)
        for a in data:
            c = tuple(inv*sum(a[j::n]) % m for j in range(n))
            assert c in old
            # All old / free coordinates must occur exactly once.
            fibres[c, a[:n*(p-1)]] += 1
            survivors[c] += int(all(a))
        assert len(fibres) == expected and max(fibres.values()) == 1
        for c in old:
            assert survivors[c] == prod(avoid(m, p, j == 0) for j in c)
        assert sum(survivors.values()) == alive
        counts.append((len(data), alive))
    return f"{len(counts)} (base size, survivors) pairs: {counts}"


def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return tuple(a)


def quotient(a, b):
    """Exact division by a monic polynomial, low coefficients first."""
    a = list(a)
    assert b[-1] == 1
    result = [0]*(len(a)-len(b)+1)
    for j in reversed(range(len(result))):
        result[j] = a[j+len(b)-1]
        for i, x in enumerate(b):
            a[i+j] -= x * result[j]
    assert not any(a)
    return tuple(result)


@lru_cache(None)
def cyclotomic(m):
    a = (-1,) + (0,)*(m-1) + (1,)
    for d in range(1, m):
        if m % d == 0:
            a = quotient(a, cyclotomic(d))
    return a


def mul(a, b, m):
    f = cyclotomic(m)
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    for k in range(len(c)-len(f), -1, -1):
        q = c[k+len(f)-1]
        for i, x in enumerate(f):
            c[k+i] -= q*x
    return trim(c[:len(f)-1])


def sub(a, b):
    n = max(len(a), len(b))
    return trim([x-y for x, y in zip(a+(0,)*(n-len(a)), b+(0,)*(n-len(b)))])


@lru_cache(None)
def root(j, m):
    return mul((1,), (0,)*(j % m)+(1,), m)


def block(a, m, c=2, seam=0):
    w = root(seam, m)
    for j in a:
        w = mul(w, mul((c,), sub((1,), root(j, m)), m), m)
    return sub((1,), w)


def fourier(m, n):
    det = (1,)
    for a in sorted(base(m, n)):
        value = block(a, m)
        assert value != (0,)
        det = mul(det, value, m)
    return det


def walk_determinant(size, period, origin, edges):
    """Newton identities for det(I-2h), h a signed sum of translations.
    Right walks start at 1. The trace of h^k is size times the return
    coefficient. Only multiples of period can return. There is no Fourier
    input here. A second cyclic factor can contribute to size even if a
    walk stays in a proper subgroup.
    """
    assert size % period == 0
    walk = {origin: 1}
    traces = []
    coeff = [1]
    for k in range(1, size+1):
        new = {}
        for u, mult in walk.items():
            v, w = edges(u)
            new[v] = new.get(v, 0) + mult
            new[w] = new.get(w, 0) - mult
        walk = {u: x for u, x in new.items() if x}
        if k % period:
            assert origin not in walk
            continue
        traces.append(size*walk.get(origin, 0))
        val, rem = divmod(-sum(x*y for x, y in zip(traces, reversed(coeff), strict=True)), k)
        assert rem == 0
        coeff.append(val)
    det = 0
    for c in reversed(coeff):
        det = (det << period) + c
    assert det % 2 == 1
    return det


def walks(m, period, ambient=False):
    e, v = projection(m, period)
    u = sorted(base(m, period))
    # Right multiplications by t and ta send (b,i,0) to (b,i+1,0)
    # and (b+X^(i+1)e,i+1,0). Encode only reachable states.
    index = {a: i for i, a in enumerate(u)}
    edges = []
    for i in range(period):
        j = (i+1) % period
        h = rot(e, j)
        for idx, a in enumerate(u):
            edges.append((j*len(u)+idx, j*len(u)+index[add(a, h, m)]))
    return walk_determinant(len(edges)*(v if ambient else 1), period, 0, edges.__getitem__)


def check_determinants():
    result = []
    for m, n, p, size, _ in PARAMETERS:
        period = n*p
        fft = fourier(m, period)
        if size <= 500:
            direct = walks(m, period)
            assert fft == (direct,), "WALK-DET: cycle disagrees with integer return traces"
            if m in (2, 4) and n == 1:
                assert walks(m, period, True) == direct**projection(m, period)[1]
        assert len(fft) == 1 and fft[0] % 2 == 1
        result.append((m, period, fft[0].bit_length(), fft[0] % 1000000007))
    expected = [(2, 3, 1, 1), (4, 3, 31, 76890618), (5, 3, 303, 850096),
                (8, 3, 181, 920212412), (10, 3, 1490, 325584435), (4, 6, 360, 683747652),
                (2, 9, 1, 1), (3, 5, 287, 29391209), (6, 5, 11849, 434549369)]
    assert result == expected
    return f"{len(result)} (M, period, bits, residue modulo 1000000007): {result}"


def check_maps():
    # A genuine nested pair. Reducing X^9=1 further to X^3=1 intertwines
    # the two actions even though p=3 divides the earlier t-order.
    def fold(a):
        return tuple(sum(a[j::3]) % 2 for j in range(3))

    source, target = base(2, 9), base(2, 3)
    assert {fold(a) for a in source} == target
    for a in source:
        assert fold(rot(a)) == rot(fold(a))
        assert fold(step(a, 2)) == step(fold(a), 2)
    e9, v9 = projection(2, 9)
    e3, v3 = projection(2, 3)
    assert fold(e9) == e3 and v9 % v3 == 0
    assert (len(source)*9*v9, len(target)*3*v3) == (145152, 36)
    # A diagonal old quotient using X=1 in F_3, and X=alpha in F_4,
    # alpha^2=alpha+1.  In A4 the two shifts satisfy s=t^2.
    # Combining S3 and A4 forces 6 | M, so p=3 must be replaced.
    def evaluate(a):
        f = fold(a)
        return sum(a) % 3, (f[0]^f[2], f[1]^f[2])

    def tx(z):
        c, (u, v) = z
        return c, (v, u^v)

    def sx(z):
        c, (u, v) = z
        return -c % 3, (u^v, u)

    e, order = projection(6, 15)  # p=5, N=3
    assert order == 120 and order % 6 == 0 and 15 % 3 == 0
    assert evaluate(e) == (1, (1, 0))
    for j in range(15):
        h = rot(e, j)
        assert evaluate(rot(h)) == tx(evaluate(h))
        assert evaluate(step(h, 6)) == sx(evaluate(h))
    image = {evaluate(tuple((u*x + v*y) % 6 for x, y in zip(e, rot(e))))
             for u, v in product(range(6), repeat=2)}
    assert len(image) == 12
    # Horizontal image generated by (0,1) and (1,2) in C2 x C3.
    assert len({(b % 2, (a+2*b) % 3) for a in range(15) for b in range(order)}) == 6
    # All height-one coefficient polynomials of degree <4 survive distinctly
    # at M=4, period=6, p=3. Signed t positions -2,...,2 also remain distinct.
    p4 = projection(4, 6)[0]
    test = {module_map(a+(0, 0), p4, 4) for a in product((-1, 0, 1), repeat=4)}
    assert len(test) == 81 and len({i % 6 for i in range(-2, 3)}) == 5
    return "145152 -> 36, M=6 period=15 -> S3 x A4 (72), separated=405"


def bad_prime():
    # p divides M: constant and sum-zero rows intersect nontrivially.
    valid = base(3, 3)
    predicted = {tuple((c+v) % 3 for v in (x, y, -x-y))
                 for c, x, y in product(range(3), repeat=3)}
    assert len(predicted) == 9 and len(valid) == 27 and predicted < valid
    assert (1, 0, 0) in valid - predicted
    return "p=M=3, false CRT gives 9 of 27"


def cancellation():
    # Two rows of sum zero in turns modulo 32. A real nonzero determinant
    # strictly BETWEEN 1/10 and 1/5 is permitted on an individual block.
    a = (2, -2, 2, -2, -4, 4)
    assert all(sum(a[j::2]) % 32 == 0 for j in range(2))
    assert step(tuple(x % 32 for x in a), 32) != (0,)*6
    assert module_map(a, projection(32, 6)[0], 32) == tuple(x % 32 for x in a)
    # For z=exp(2*pi*i/32) the sums z^j+z^(-j), j=2,4, are positive.
    # Identify them algebraically with sqrt(2+sqrt(2)) and sqrt(2).
    def cosine_sum(j):
        return sub(root(j, 32), mul((-1,), root(-j, 32), 32))

    u, v = cosine_sum(2), cosine_sum(4)
    assert mul(v, v, 32) == (2,)
    assert sub(mul(u, u, 32), v) == (2,)
    x = mul((4,), sub((2,), u), 32)
    y = mul((4,), sub((2,), v), 32)
    assert block(a, 32) == sub((1,), mul(mul(x, x, 32), y, 32))
    lo, hi = F(14142, 10000), F(14143, 10000)
    assert lo**2 < 2 < hi**2
    assert (2-F(61, 400))**2 < 2+lo < 2+hi < (2-F(60, 400))**2
    assert F(23, 10) < 4*(2-hi) < 4*(2-lo) < F(24, 10)
    assert F(1, 10) < 1-F(61, 100)**2*F(24, 10)
    assert 1-F(60, 100)**2*F(23, 10) < F(1, 5)
    norm = (1,)
    for j in range(1, 32, 2):
        norm = mul(norm, block(tuple(j*x for x in a), 32), 32)
    assert len(norm) == 1 and norm[0] % 2 == 1 and norm[0] > 1
    return norm[0]


def convolution(elements, shift, lamp):
    # Left convolution by 1 - 2t + 2ta on an enumerated finite group.
    where = {u: j for j, u in enumerate(elements)}
    A = [[int(i == j) for j in range(len(elements))] for i in range(len(elements))]
    for j, u in enumerate(elements):
        A[where[shift(u)]][j] -= 2
        A[where[shift(lamp(u))]][j] += 2
    return A


def gaussian_mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def cycles(mutate):
    # M=4,N=1,p=3. The old summand is killed by localization at 1+X.
    # Coordinates on (Z/4)[X]/(1+X+X^2), X(u+vX)=-v+(u-v)X.
    group = list(product(range(4), range(4), range(3)))
    def shift(g):
        u, v, j = g
        return -v % 4, (u-v) % 4, (j+1) % 3
    def lamp(g):
        u, v, j = g
        return (u+1) % 4, v, j
    direct = det(convolution(group, shift, lamp))
    # Use the entire shift period even for characters of shorter orbit.
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    result = (1, 0)
    surviving = 0
    for u, v in product(range(4), repeat=2):
        orbit = [u, v, (-u-v) % 4]
        if mutate and (u, v) == (1, 1):
            orbit[2] = 0
        w = (1, 0)
        for j in orbit:
            a, b = roots[j]
            w = gaussian_mul(w, (2 - 2*a, -2*b))
        surviving += w != (0, 0)
        result = gaussian_mul(result, (1-w[0], -w[1]))
    assert result == (direct, 0), "CYCLE: CRT lamp orbit disagrees with 48x48 integral convolution"
    assert direct == 1025**3 and surviving == 6
    assert projection(4, 3)[1] == 6
    assert walks(4, 3, ambient=True) == direct**6 == 1025**18
    return "6/16 surviving, subgroup (48) det=1025^3, quotient (288) det=1025^18"


def totient(n):
    return sum(gcd(i, n) == 1 for i in range(n))


def euler_product(n):
    acc = F(1)
    for p in range(2, n+1):
        if n % p:
            continue
        power = 1
        while n % p == 0:
            n //= p
            power *= p
        acc *= F(p * power**2 + 1, (p + 1) * power**2)
    return acc


def twists():
    tests = 0
    for n in range(1, 16):
        for r in (n, 2*n):
            for s in range(n):
                count = 0
                for i in range(n):
                    d = n // gcd(i, n)
                    for j in range(r):
                        count += (d*(i*s + n*j)) % (n*r) == 0
                g = gcd(n, s)
                assert count == sum(d*totient(d) for d in range(1, g+1) if g % d == 0)
                assert F(count, n*r) == euler_product(g) * F(g*g, n*r)
                tests += 1
    assert tests == 240
    assert euler_product(9) == F(61, 81)
    return "240 central twists, L(9)=61/81"


def h3():
    # Heisenberg group modulo 3. Left translation by t shears y into the center.
    group = list(product(range(3), repeat=3))
    def shift(g):
        y, z, t = g
        return y, (y+z) % 3, (t+1) % 3
    def lamp(g):
        y, z, t = g
        return (y+1) % 3, z, t
    assert shift(lamp(group[0])) != lamp(shift(group[0]))
    direct = det(convolution(group, shift, lamp))
    # Primitive central characters hit. Other two nonzero cycles are conjugates.
    assert direct == 1 + 3*24**2 == 1729
    return direct


def heisenberg():
    # y^r=z^s, t^k=y^b z^u. Include both nontrivial seams and y-twists.
    cases = ((2, 2, 2, 1, 0, 1), (2, 4, 2, 1, 2, 1), (3, 3, 3, 1, 0, 1),
             (3, 6, 3, 2, 3, 2), (2, 10, 2, 1, 2, 0), (4, 4, 4, 0, 0, 1))
    out = []
    for n, r, k, s, b, u in cases:
        assert r % n == k % n == b % n == 0

        def normal(x, z, i):
            q, i = divmod(i, k)
            x += b*q
            z += u*q
            q, x = divmod(x, r)
            return x, (z+s*q) % n, i

        def edges(state):
            x, z, i = state
            return normal(x, z, i+1), normal(x+1, z+i+1, i+1)

        size = n*r*k
        direct = walk_determinant(size, k, (0, 0, 0), edges)
        m = n*r
        value, hits = (1,), 0
        for z in range(n):
            d = n // gcd(z, n)
            for j in range(r):
                a = s*z+n*j
                row = tuple((a+i*r*z) % m for i in range(k))
                phase = u*r*z + b*a
                hits += int(0 in row)
                assert (0 in row) == (d*a % m == 0)
                value = mul(value, block(row, m, 2, phase), m)
        g = gcd(n, s)
        assert hits == sum(g // gcd(j, g) for j in range(g))
        assert value == (direct,) and direct % 2
        out.append((size, hits, direct))
    # A singular example. On H mod 2, (1-2t)(1-y) has two
    # vanishing layers at the same phase for some characters.
    # In a 2-cycle with one nonzero column, that column has squared norm 20.
    # Of four characters, one gives zero rank, two give rank one, and
    # (eta,zeta)=(-1,1) gives determinant -12 and full rank.
    # Check via det(I+x A^* A) using a permutation-free exterior recursion.
    points = list(product(range(2), repeat=3))
    cols = []
    for x, z, i in points:
        v = [0]*8
        for j, w, c in ((0, 0, 1), (0, 1, -1), (1, 0, -2), (1, 1, 2)):
            at = ((x+w) % 2, (z+j*(x+w)) % 2, (i+j) % 2)
            v[points.index(at)] += c
        cols.append(v)
    gram = [[sum(x*y for x, y in zip(a, b)) for a in cols] for b in cols]
    polynomial = {0: [1]}
    for i, row in enumerate(gram):
        nxt = {}
        for mask, co in polynomial.items():
            for j, a in enumerate(row):
                if (mask >> j) & 1:
                    continue
                sign = (-1)**((mask >> (j+1)).bit_count())
                w = nxt.setdefault(mask | (1 << j), [0]*(i+2))
                for d, z in enumerate(co):
                    w[d] += sign*z*(i == j)
                    w[d+1] += sign*z*a
        polynomial = nxt
    coeff = trim(polynomial[255])
    assert len(coeff) == 5 and coeff[-1] == 20**2 * 12**2
    assert out == [(8, 1, -1215), (16, 1, -1638975), (27, 1, 12429879553),
                   (54, 1, 10340299646486609345), (40, 1, -26916344920575),
                   (64, 11, -4551909375)]
    assert coeff == (1, 80, 2144, 21760, 57600)
    return out, coeff


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        print("usage: python -B verify_certificates.py [--mutate]", file=sys.stderr)
        return 2

    first = (sections(), localization(), check_maps(), bad_prime(),
             cycles("--mutate" in sys.argv), check_determinants())
    norm = cancellation()
    assert norm == 2630980647348066218315121285121
    seam, gram = heisenberg()
    results = first + (
        f"1/10 < block determinant < 1/5, cyclotomic norm={norm}",
        twists(),
        f"level 3 det={h3()}, {len(seam)} (order, hits, determinant) triples: {seam}",
        f"det(I+x Gram) coefficients={gram}, rank=4",
    )
    assert len(results) == len(CASES) == 10
    for name, value in zip(CASES, results, strict=True):
        print(name, value)
    print("PASS 10/10 exact finite checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
