"""Independent, deterministic PC-90175 check. Only Python's standard library is used.

Each edge has a rate-one clock overwriting the pair with law (3,1,1,3)/8.
All probabilities, fluxes, and coefficients of formal logs are exact.
Decimal logarithms are used only to display information in nats.
"""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

PAIR = (3, 1, 1, 3)
RESIDUAL = (5, 1, 1, 5)
N = 7
# Edges 0..N cover (e-1,e). The two trial cuts are inside sites 1..5.
CUTS = (2, 5)


def words(n):
    return product(range(2), repeat=n)


def mark(x, y):
    return F(PAIR[2*x+y], 8)


@cache
def line(w):
    """First touching edge backwards in time. Remaining subwords use disjoint clocks."""
    n = len(w)
    if not n:
        return F(1)
    p = (line(w[1:]) + line(w[:-1])) / 2
    for i in range(n-1):
        p += line(w[:i]) * mark(*w[i:i+2]) * line(w[i+2:])
    return p/(n+1)


def ring_test(n=5):
    # With the newest edge fixed, its complement has the ordinary line law.
    states = list(words(n))
    pi = {}
    for w in states:
        pi[w] = sum(mark(*x[:2])*line(x[2:]) for i in range(n)
                    for x in [w[i:]+w[:i]]) / n
    assert min(pi.values()) > 0 and sum(pi.values()) == 1
    rates, drift = Counter(), Counter()
    for x in states:
        for i in range(n):
            for pair in words(2):
                y = list(x)
                y[i], y[(i+1) % n] = pair
                y = tuple(y)
                if x != y:
                    rates[x, y] += mark(*pair)
                    drift[y] += pi[x]*mark(*pair)
                    drift[x] -= pi[x]*mark(*pair)
    assert all(t == 0 for t in drift.values())
    x, y = (0,)*n, (1, 1)+(0,)*(n-2)
    current = pi[x]*rates[x,y] - pi[y]*rates[y,x]
    assert current != 0
    print(f"Ring N={n}, pi*L=0, all-zero to 110...0 net probability current {current}")


def timing_table():
    # Age is Exp(1). Recent means age < log(2). K recent edges is binomial.
    # Given K, every full age ranking still has probability 1/(N+1)!.
    # Integrate out rankings except recent bits and winners at each site.
    m = N+1
    timing = Counter()
    for ranks in permutations(range(m)):
        left = tuple(int(a < b) for a, b in zip(ranks, ranks[1:]))
        for k in range(m+1):
            recent = tuple(int(j < k) for j in ranks)
            timing[recent, left] += comb(m, k)
    total = 2**m * factorial(m)
    assert sum(timing.values()) == total
    return timing, total


def eligible(t):
    return tuple(e for e in CUTS if t[0][e-1:e+2] == (0, 1, 0))


def time_swap(x, y, e):
    # Columns <=e stay. At site e the boundary comparison is always won by e.
    return (x[0][:e+1]+y[0][e+1:], x[1][:e]+y[1][e:])


def check_input(timing):
    # Check every possible time splice, including ones eventually blocked by marks.
    # Full independent edge marks have law uniform/4 + 3*residual/4.
    # Their product weights are invariant under each coordinate transposition.
    atoms = {(b,j): F(1 if b else RESIDUAL[j], 16)
             for b in (0,1) for j in range(4)}
    assert sum(atoms.values()) == 1
    for j in range(4):
        assert atoms[0,j]+atoms[1,j] == F(PAIR[j], 8)
    # Include both trial marks and test the actual selected swap on their
    # full mark space whenever both timing patterns are present in both copies.
    marks = {(a,b):atoms[a]*atoms[b] for a,b in product(atoms, repeat=2)}
    for x,y in product(marks, repeat=2):
        cuts = tuple(i for i in (0,1) if x[i][0] and y[i][0])
        if cuts:
            k = cuts[0]+1
            a,b = x[:k]+y[k:], y[:k]+x[k:]
            assert marks[a]*marks[b] == marks[x]*marks[y]
            assert cuts == tuple(i for i in (0,1) if a[i][0] and b[i][0])
    for e in CUTS:
        allowed = [x for x in timing if e in eligible(x)]
        for x,y in product(allowed, repeat=2):
            a,b = time_swap(x,y,e), time_swap(y,x,e)
            assert a in timing and b in timing
            assert timing[a]*timing[b] == timing[x]*timing[y]
            assert (time_swap(a,b,e), time_swap(b,a,e)) == (x,y)
            assert set(eligible(a)) & set(eligible(b)) == set(eligible(x)) & set(eligible(y))
            # Compare source edge and source copy for EACH output site.
            for j in range(N):
                src = j + 1 - a[1][j]
                original = x if j < e else y
                if j == e:  # edge e supplies both sites of its common hole
                    original = x
                assert src == j+1-original[1][j] and (src <= e) == (j <= e)
        print(f"Cut edge {e}, {len(allowed)**2} ordered clock pairs checked")


def stationary_table(timing, total):
    # Each edge winning both sites contributes a joint mark. A single win is fair.
    # Status 0 means no timing pattern, 1 residual, 2 uniform. No assumption of
    # independence of the outputs across a cut is used to compute this table.
    hist = Counter()
    for (recent,left), weight in timing.items():
        both = tuple(e for e in range(1,N) if left[e-1:e+1] == (0,1))
        possible = eligible((recent,left))
        assert set(possible) <= set(both)
        hist[both,possible] += weight
    mass = Counter()
    for (both,possible), count in hist.items():
        for flags in product(*[(1,2) if e in possible else (0,) for e in CUTS]):
            for y in words(N):
                w = F(count, total*2**(N-2*len(both)))
                for e in both:
                    j = 2*y[e-1]+y[e]
                    if e in possible:
                        w *= F(1 if flags[CUTS.index(e)] == 2 else RESIDUAL[j], 16)
                    else:
                        w *= F(PAIR[j],8)
                mass[y,flags] += w
    marginal = Counter()
    for (y,flags), w in mass.items():
        marginal[y] += w
    assert sum(mass.values()) == 1 and min(mass.values()) > 0
    assert all(marginal[y] == line(y) for y in words(N))
    return mass


def candidates(x, y):
    return tuple(e for e,a,b in zip(CUTS,x[1],y[1]) if a == b == 2)


def splice(x,y,e):
    return x[0][:e]+y[0][e:], tuple(a if k <= e else b for k,a,b in zip(CUTS,x[1],y[1]))


def exchange(mass):
    fibers = defaultdict(list)
    for x in mass:
        fibers[x[0][1:-1]].append(x)
    assert len(fibers) == 2**(N-2)
    law = Counter()
    history = Counter()
    failure = tv = F(0)
    seen = set()
    broken = set()
    wrong_back = 0
    collision_mass = sum(sum(mass[x] for x in fiber)**2 for fiber in fibers.values())
    assert any(line(w) != line(w)**2 / collision_mass for w in fibers)

    def unsafe(x,y):
        # Negative control. One extra look at copy one's rightmost bit can
        # create an earlier admissible cut when the second cut is used.
        for e in candidates(x,y):
            if e == CUTS[1] or x[0][-1] == 0:
                return splice(x,y,e), splice(y,x,e)
        return x,y

    for w, fiber in fibers.items():
        p = sum(mass[x] for x in fiber)
        assert p == line(w)
        mixed, true = Counter(), Counter()
        bad = F(0)
        for x,y in product(fiber,repeat=2):
            prob = mass[x]*mass[y]/p
            wrong = unsafe(x,y)
            broken.add(wrong)
            wrong_back += unsafe(*wrong) != (x,y)
            cuts = candidates(x,y)
            history[cuts] += 1
            a,b = x,y
            if cuts:
                e = cuts[0]
                a,b = splice(x,y,e), splice(y,x,e)
                assert candidates(a,b) == cuts
                back = candidates(a,b)[0]
                assert (splice(a,b,back), splice(b,a,back)) == (x,y)
                assert a[0] == x[0][:1]+w+y[0][-1:]
                assert b[0] == y[0][:1]+w+x[0][-1:]
            else:
                bad += prob
            assert a[0][1:-1] == b[0][1:-1] == w
            assert mass[a]*mass[b]/p == prob and (a,b) not in seen
            seen.add((a,b))
            law[a] += prob
            mixed[x[0][0],y[0][-1]] += prob
            true[x[0][0],x[0][-1]] += prob
        diff = sum(abs(mixed[k]-true[k]) for k in words(2))/2
        assert diff <= bad
        failure += bad
        tv += diff
    assert law == mass and 0 < tv <= failure < 1 and len(history) == 4
    assert wrong_back and len(broken) < len(seen)
    print(f"Unsafe lookahead fails involution on {wrong_back} pairs and misses {len(seen)-len(broken)} images")
    print(f"Ordinary equality conditioning changes the buffer marginal, collision mass {collision_mass}")
    print(f"Input timing classes and mark branches projected to {len(mass)} word/status states")
    print(f"All {len(seen)} Q pairs invariant, counts by admissible cuts {dict(history)}")
    print(f"Joint TV {tv} <= Q(failure) {failure}")


# Use rational coefficients of log(rational) as formal vectors. Exact cancellation
# certifies all equalities without relying on floating-point agreement.
@cache
def entropy(n):
    out = Counter()
    for w in words(n):
        p = line(w)
        out[p] -= p
    assert sum(out.values()) == -1
    return out


def block(a,l,c):
    out = Counter()
    out.update(entropy(a+l))
    out.update(entropy(l+c))
    out.subtract(entropy(l))
    out.subtract(entropy(a+l+c))
    return out


def cmi(measure, X, W, Y):
    def pick(x, indices):
        return tuple(x[i] for i in indices)
    joint, pxw, pwy, pw = Counter(), Counter(), Counter(), Counter()
    for x,p in measure.items():
        a,b,c = pick(x,X),pick(x,W),pick(x,Y)
        joint[a,b,c] += p
        pxw[a,b] += p
        pwy[b,c] += p
        pw[b] += p
    terms = Counter()
    for (a,b,c),p in joint.items():
        terms[p] += p
        terms[pw[b]] += p
        terms[pxw[a,b]] -= p
        terms[pwy[b,c]] -= p
    return terms


def evaluate(terms):
    with localcontext() as ctx:
        ctx.prec = 50
        def dec(x):
            return Decimal(x.numerator)/x.denominator
        return sum(dec(v)*dec(k).ln() for k,v in terms.items() if v)


def telescope(max_n=9):
    triples = pairs = 0
    for n in range(3,max_n+1):
        measure = {x:line(x) for x in words(n)}
        for a in range(1,n-1):
            for l in range(1,n-a):
                c = n-a-l
                X = tuple(reversed(range(a)))
                Y = tuple(range(a+l,n))
                B = tuple(range(a,a+l))
                full = cmi(measure,X,B,Y)
                assert full == block(a,l,c)
                summed = Counter()
                for i,j in product(range(a),range(c)):
                    W = X[:i]+B+Y[:j]
                    assert sorted(W) == list(range(X[i]+1,Y[j]))
                    term = cmi(measure,(X[i],),W,(Y[j],))
                    assert term == block(1,l+i+j,1)
                    summed.update(term)
                    pairs += 1
                assert full == summed
                triples += 1
                if (a,l,c) == (3,2,4):
                    print(f"CMI(3,2,4) = {evaluate(full):.15g} nats")
    assert evaluate(block(1,5,1)) > 0
    print(f"Exact log coefficients agree for {triples} triples and {pairs} enlarged buffers")


if __name__ == "__main__":
    ring_test()
    times, denominator = timing_table()
    check_input(times)
    exchange(stationary_table(times,denominator))
    telescope()
    print("INDEPENDENT CHECKS PASSED")
