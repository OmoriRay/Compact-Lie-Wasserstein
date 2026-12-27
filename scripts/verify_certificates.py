"""Deterministic transport checks. Run with python -B. No project imports or file I/O.

Exact arithmetic for exponents, mixed differences, delayed transfers and budgets.
Numerical tests exercise analytic estimates on finite examples only.
"""
import cmath
import math
from fractions import Fraction as F
from itertools import product
from math import cos, exp, pi, prod, sin, sqrt


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def rates():
    # (dimension, rank, real trace-image dimension, W_inf trace power,
    #  trace power at p=2D, full-coordinate W_inf power).
    cases = {
        "SU2": (3, 1, 1, F(1, 2), F(7, 12), F(1, 2)),
        "SU3": (8, 2, 2, F(1, 5), F(9, 40), F(1, 5)),
        "USp4": (10, 2, 1, F(2, 11), F(21, 110), F(1, 6)),
        "USp6": (21, 3, 1, F(1, 11), F(43, 462), F(1, 12)),
        "SO4": (6, 2, 1, F(2, 7), F(13, 42), F(1, 4)),
        "G2": (14, 2, 1, F(2, 15), F(29, 210), F(1, 8)),
        "SU4": (15, 3, 2, F(2, 17), F(32, 255), F(1, 9)),
        "SO3": (3, 1, 1, F(1, 2), F(7, 12), F(1, 2)),
    }
    for group, (D, r, t, end, mid, full) in cases.items():
        check(D >= 3*r and (D-r) % 2 == 0, "root count")
        for k in {r, t, D}:  # k=D gives the orbital algebra only
            H = F(2, D+k)
            for inv in (F(0), F(1, 2*D), F(1, D+1), F(1, D)):
                target = H*(1+k*inv)
                check(2*inv + H*(1-D*inv) == target, "fine sum")
                check(1 + H*(1-F(D+k, 2)+k*inv) == target, "coarse sum")
                check(1-F(D+k, 2)+k*inv < 0, "coarse sign")
                check((target == F(2, D)) == (inv == F(1, D)), "crossing")
                if k == D:
                    check(target == F(1, D)+inv, "orbital")
                else:
                    check(target < F(2, D)+inv, "identity image is smaller")
            if k == t:
                check(H == end and H*(1+F(k, 2*D)) == mid, group)
            if k == r:
                check(H == full, "full coordinates")
            # Make both endpoints dyadic, with exactly k*4+1 scales.
            eta = F(1, 2**(2*D*(D+k)))
            blocks = []
            for j in range(4*k+1):
                h = F(1, 2**(4*D+j))
                mass = eta**2/h**D
                check(h**k <= mass <= 1, "packing")
                blocks.append((h, mass))
            check(blocks[0][1] == blocks[0][0]**k and blocks[-1][1] == 1, "endpoints")
            for p in (1, D, D+1):
                costs = [h**p * mass for h, mass in blocks]
                if p == D:
                    check(sum(costs) == len(costs)*eta**2, "critical logarithm")
                else:
                    check(max(costs) == costs[-1 if p < D else 0], "dominant block")
        print(group, "D", D, "trace powers p=D,2D,inf", F(2, D), mid, end,
              "full inf", full)


def exact_walk():
    """Enumerate all endpoint decisions using rational orthogonal projections."""
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def add(x, a, y):
        return tuple(u+a*v for u, v in zip(x, y))

    vectors = [(F(3, 5), F(4, 5), F(0)), (F(0), F(1), F(0)),
               (F(1, 2), F(0), F(1, 2)), (F(0), F(0), F(1)),
               (F(1), F(0), F(0))]
    n = len(vectors)
    units = [tuple(F(i == j) for i in range(n)) for j in range(n)]
    zero = (F(0),)*3

    def project(pivot, alive):
        # Carry the site coefficients with each projected vector.
        basis = []
        for i in [j for j in alive if j != pivot]+[pivot]:
            r, d = vectors[i], units[i]
            for v, w in basis:
                a = -dot(r, v)/dot(v, v)
                r, d = add(r, a, v), add(d, a, w)
            if i == pivot:
                assert d[i] == 1 and all(dot(r, vectors[j]) == 0 for j in alive if j != i)
                return r, d
            if r != zero:
                basis.append((r, d))

    def branches(x, mass, phases, partial=zero, steps=0):
        alive = [i for i, a in enumerate(x) if 0 < a < 1]
        if not alive:
            yield x, mass, phases
            return
        pivot = alive[0]
        r, d = project(pivot, alive)
        limits = [(edge-a)/b for a, b in zip(x, d) if b for edge in (0, 1)]
        lo = max(t for t in limits if t < 0)
        hi = min(t for t in limits if t > 0)
        for step, prob in [(lo, hi/(hi-lo)), (hi, -lo/(hi-lo))]:
            y = add(x, step, d)
            assert all(0 <= a <= 1 for a in y)
            v = add(partial, step, r)
            if y[pivot] in (0, 1):
                assert dot(v, v) <= 1 and all(dot(v, w) == 0 for w, _ in phases)
                assert all(dot(v, w) == 0 for a, w in zip(y, vectors) if 0 < a < 1)
                yield from branches(y, mass*prob, phases+[(v, steps+1)])
            else:
                yield from branches(y, mass*prob, phases, v, steps+1)

    leaves = 0
    longest = 0
    for nums in [(7, 2, 4, 5, 3), (1, 8, 3, 1, 7), (4, 4, 4, 4, 4)]:
        a = tuple(F(v, 9) for v in nums)
        paths = list(branches(a, F(1), []))
        leaves += len(paths)
        assert sum(m for _, m, _ in paths) == 1
        assert all(sum(m*b[i] for b, m, _ in paths) == a[i] for i in range(n))
        for b, _, phases in paths:
            longest = max(longest, *(k for _, k in phases))
            assert all(v in (0, 1) for v in b)
            total = zero
            for x, y, v in zip(a, b, vectors):
                total = add(total, y-x, v)
            assert total == tuple(sum(v[j] for v, _ in phases) for j in range(3))
            for u in vectors:
                assert sum(dot(v, u)**2 for v, _ in phases) <= dot(u, u)
    assert leaves == 92 and longest > 1
    print("PASS exact walk leaves", leaves, "longest phase", longest)


def critical_cells():
    # h varies by 16, so quarter-integer powers still give dyadic ratios.
    for D, s in [(3, F(1)), (3, F(3, 2)), (3, F(2)), (6, F(2)),
                 (8, F(2)), (10, F(2)), (14, F(2))]:
        B = (D+s)/2
        pc = D/(B-1)
        assert (pc == 2) == (s == 2)
        for offset in (-1, 0, 1):
            p = pc + F(offset, 4)/(B-1)
            costs = []
            for i in range(33):
                # Base-two logarithms of H, eta, h, amplitude and displacement.
                H, eta, h = -128, -128*B, -128+4*i
                amplitude = eta-B*h
                v = amplitude+h
                assert amplitude <= 0 and eta <= v <= H
                power = D*h+p*v
                assert power == pc*eta+(p-pc)*v
                costs.append(F(2)**int(power-(D+p)*H))
                assert power-(D+p)*H == -offset*i
            ratio = F(2)**(-offset)
            expected = (1-ratio**33)/(1-ratio) if offset else 33
            assert sum(costs) == expected
    for r, m in [(1, 1), (2, 2), (2, 4), (3, 9), (5, 13), (8, 8)]:
        D = r+2*m
        H = F(1, 2**40)
        eta = H**D
        N = 19/eta
        for i in range(1, 20):
            t = H*4**i
            h = H*H/t
            cells = (t/h)**r
            count = N*h**r*t**(2*m)
            assert count == N*eta*(t/H)**(D-2*r)
            assert count*cells == N*t**D
            assert cells*t**(2*m)*h**(2*r+2*m) == eta**2
            assert t**D*h**D == eta**2
    print("PASS exact critical sums and moving sample counts")


def subsets(indices):
    return [tuple(i for i, bit in zip(indices, mask) if bit)
            for mask in product((0, 1), repeat=len(indices))]


def shift(j, axes, step):
    return tuple(x + step*(i in axes) for i, x in enumerate(j))


def normalized_pair(i, j, degree):
    """Two-point conditional model on a shrinking SU(2) shell."""
    if degree == 0:
        return 1., 0.
    period = (23+2*i)*4**j

    def value(u):
        n = degree+1
        return sin(2*pi*((u*n) % period)/period)/(n*sin(2*pi*u/period))

    left, right = value(1), value(2)
    return (left+right)/2, (left-right)/2


def quotas(d, singleton):
    # Non-identical rational tail ratios. Last cell aggregates its entire tail.
    axes = tuple(range(d))
    indices = subsets(axes)
    N = 10**14 + 153
    sizes = tuple(1 if singleton and i == d-1 else 6 for i in axes)
    grid = list(product(*(range(v) for v in sizes)))
    tails = {}
    for j in grid:
        tails[j] = F(N, prod(31+3*i+step for i in axes for step in range(j[i])))
    floors = {j: int(x) for j, x in tails.items()}

    def mixed(t, j):
        return sum((-1)**len(I)*t.get(shift(j, I, 1), 0) for I in indices)

    exact = {j: mixed(tails, j) for j in grid}
    count = {j: mixed(floors, j) for j in grid}
    live = [j for j in grid if count[j]]
    check(sum(count.values()) == sum(exact.values()) == N, "total quota")
    check((1+F(1, 31))**d-1 <= F(1, 4), "tail ratio")
    for j in grid:
        check((count[j] > 0) == (tails[j] >= 1) and count[j] >= 0, "live set")
        check(not count[j] or 4*count[j] >= tails[j], "positive floor margin")
    # Invert the tensor difference using reverse prefix sums.
    anchor = count.copy()
    for i in axes:
        for j in reversed(grid):
            anchor[j] += anchor.get(shift(j, (i,), 1), 0)
    check(anchor == floors, "all anchored rectangles")
    a = [[F((-1)**j*(i+2), i+3+j) for j in range(sizes[i])] for i in axes]
    lhs = sum((count[j]-exact[j])*prod(a[i][j[i]] for i in axes) for j in grid)
    rhs = sum((floors[j]-tails[j])*prod(a[i][j[i]] -
              (a[i][j[i]-1] if j[i] else 0) for i in axes) for j in grid)
    check(lhs == rhs, "summation by parts including empty cells")

    # At each source inject signed Walsh details. Incoming corrections are
    # accumulated in the recipient's own coordinates before testing moments.
    # These are synthetic rounding errors; no assertion of GSW simulation.
    totals = {j: {} for j in live}
    inbound = {j: 0 for j in live}
    short = dict(inbound)
    sources = []
    multi = 0
    for j in sorted(live, key=sum, reverse=True):
        check(2*inbound[j] < count[j], "incoming positivity in every binary cell")
        for A in indices[1:]:
            for I in subsets([i for i in axes if i not in A and j[i]])[1:]:
                short[shift(j, I, -1)] += 1
            for delay in (2, 3, 4):
                amp = (-1)**(sum(j)+sum(A)+delay)
                free = [i for i in axes if i not in A and j[i] >= delay]
                sources.append((j, A, delay, amp))
                for I in subsets(free):
                    k = shift(j, I, -delay)
                    check(count[k] > 0, "empty recipient")
                    if I:
                        check(sum(k) < sum(j), "processing order")
                        check(exact[j]*30**(delay*len(I)) <= exact[k], "recipient budget")
                        inbound[k] += abs(amp)
                    multi += len(I) >= 2
                    totals[k][A] = totals[k].get(A, 0) + (-1)**len(I)*amp
    if d >= 3 and not singleton:
        check(multi > 0, "no double transfer exercised")
    short_ratio = max(F(short[j], count[j]) for j in live)
    if d == 4 and not singleton:
        check(short_ratio >= F(1, 2), "one-step budget negative control")
    peak = 0.
    for mask in indices:
        for freq in (1, 10**24+19):
            degrees = [freq*(2*i+1) if i in mask else 0 for i in axes]
            pair = [[normalized_pair(i, j, degrees[i]) for j in range(sizes[i])]
                    for i in axes]
            direct = sum(weight*prod(pair[i][j[i]][int(i in A)] for i in axes)
                         for j in live for A, weight in totals[j].items())
            factored = 0.
            for j, A, delay, amp in sources:
                term = amp
                for i in axes:
                    mean, detail = pair[i][j[i]]
                    if i in A:
                        term *= detail
                    else:
                        term *= mean-(pair[i][j[i]-delay][0] if j[i] >= delay else 0)
                if any(i not in mask and (i in A or j[i] >= delay) for i in axes):
                    check(term == 0, "trivial cancellation")
                factored += term
            gap = abs(direct-factored)
            check(gap <= 2e-10*max(abs(direct), abs(factored), 1e-35), "mixed product")
            peak = max(peak, gap)
    # Omit the double transfer in a (nontrivial,1,1) example.
    if d >= 3 and not singleton:
        c = normalized_pair(0, 0, 1)[1]
        check(abs(c-c-c) > .001 and c-c-c+c == 0, "negative control")
    print("quota", d, "singleton", singleton, "live", len(live),
          "multi", multi, "max gap %.3g" % peak, "incoming ratio %.3g" %
          max(inbound[j]/count[j] for j in live), "one step %.3g" % short_ratio)


def envelopes():
    # Taylor/envelope inequality, the deterministic far-frequency margin,
    # and one explicit choice of abstract union-bound constants.
    for rank in (1, 2, 4, 8):
        for n in range(2, 28):
            for j in range(-96, 97):
                v, u = 2.**j, 2.**(j-n)
                lhs = (u**(rank+1-rank/2)*min(1, v**-.5)
                       if u <= 1 else 1/v+1/sqrt(u*v))
                check(lhs <= 2.000001*2**(-(n+abs(j))/4), "detail envelope")
    for d in (2, 4, 8):
        cb, c2 = 12, 32
        c3 = cb+4+(1+d*c2)//4
        check(3*c2/4 > cb/2+8/2+2, "far frequencies")
        check(c3 > cb+(1+d*c2)/4+2, "net replacement")
        c4 = 10*d*c3
        c5 = 2*(c4+10)
        ratio = exp(c4-c5/2)
        check(4*exp(.25)*ratio/(1-ratio) < 1, "infinite walk union")
    print("PASS detail envelopes and illustrative net budgets")


def spectral_checks():
    # Haar on SU(2) has density 2 sin(theta)^2 / pi.
    size = 257
    angles = [pi * j / size for j in range(1, size)]
    basis = [[sin(n * x) for x in angles] for n in range(1, 34)]
    for i, a in enumerate(basis):
        for j, b in enumerate(basis):
            gram = 2 * sum(x*y for x, y in zip(a, b)) / size
            check(abs(gram - (i == j)) < 1e-12, "character Gram matrix")
    # SU(2) with F=d. The sine transform of (1+eps*chi_d)*sin(theta)
    # gives all character moments in the dyadic shell [R,2R).
    for R in (4, 16):
        d = R+1
        eps = 1/(2*d)
        eta = eps/R**1.5
        density = [s+eps*t for s, t in zip(basis[0], basis[d-1])]
        moments = [2*math.fsum(x*y for x, y in zip(density, row))/size
                   for row in basis[R-1:2*R-1]]
        energy = math.fsum(c*c for c in moments)
        check(abs(energy/(eta**2*R**3)-1) < 1e-12, "dyadic energy saturation")
        check(abs(moments[d-R])/d > eta, "operator bound negative control")
    coeff = {n: F((-1)**n*n, 256) for n in range(2, 34)}
    energy = sum(c*c/(n*n-1) for n, c in coeff.items())
    pairing = 0.
    for column in zip(*basis):
        g = sum(float(c)*column[n-1] for n, c in coeff.items())
        u = sum(float(c/(n*n-1))*column[n-1] for n, c in coeff.items())
        pairing += 2*g*u/size
    check(abs(pairing - float(energy)) < 1e-14, "Poisson energy")
    # A2 in simple-coroot coordinates, including the two near-wall rays.
    for a, b in product(range(17), repeat=2):
        x, y = a+1, b+1
        dim = x*y*(x+y)//2
        orbit = {(x, y), (-x, x+y), (x+y, -y), (-y, -x),
                 (-x-y, x), (y, -x-y)}
        for u, v in orbit:
            root = u*v*(u+v)
            lap = 3 - (u*u + u*v + v*v)
            check(abs(root) == 2*dim, "Weyl multiplier")
            check((lap*root**2 == 0) == (a == b == 0), "trivial cancellation")
            if not a and not b:
                check(root != 0, "missing Laplacian negative control")
    for alpha in (F(0), F(1, 4), F(1, 2), F(1), F(2)):
        s = 1 + 2*alpha
        B = (3+s)/2
        if s < 2:
            p = 3/(B-1)
            check(p > 2 and 2+(2-s)/(B-1) == p, "weak tail")
        elif s == 2:
            check(B == F(5, 2), "borderline energy")
        else:
            check((1+3/s)/B == 2/s, "orbital crossing")
    print("PASS spectral identities, dyadic energy, Weyl walls and orbital regimes")


def signs_and_geometry():
    left, right = [1], [1]
    for level in range(11):
        check(len(left) == 2**level and set(left) <= {-1, 1}, "sign support")
        # All Fourier coefficients of the complementary norm identity.
        for lag in range(len(left)):
            coeff = sum(left[i]*left[i-lag]+right[i]*right[i-lag]
                        for i in range(lag, len(left)))
            assert coeff == (0 if lag else 2**(level+1))
        for j in range(37):
            t = 2*pi*j/37
            z = complex(cos(t), sin(t))
            a = b = 0j
            for x, y in zip(reversed(left), reversed(right)):
                a, b = z*a+x, z*b+y
            check(abs((abs(a)**2+abs(b)**2)/2**(level+1)-1) < 1e-11,
                  "Rudin-Shapiro norm")
        left, right = left+right, left+[-x for x in right]

    for j in range(1, 25):
        a = F(1, 2**j)
        for r in range(1, 6):
            for k in range(1, r+1):
                # Squared axes with k nonzero singular values <= 1.
                axes = [a*a/(a+(F(i+1, r)**2 if i < k else 0)) for i in range(r)]
                check(prod(axes) >= a**(r+k)/2**k, "ellipsoid volume")
                check(all(a*a/2 <= x <= a for x in axes), "axis bounds")
        # Non-axis-aligned rank one derivative (3/5,4/5).
        x, y = F(3, 5), F(4, 5)
        det = (x*x+a)*(y*y+a)-(x*y)**2
        check(det == a*(1+a), "rotated determinant")
        check(a**4/det >= a**3/2, "rotated volume")

    # Midpoint quadrature at a quadratic stationary point.
    for j in range(3, 10):
        freq, size = 2**j, 2**15
        value = sum(cos(freq*((i+.5)/size)**2) for i in range(size))/size
        check(.3 < sqrt(freq)*value < 1., "stationary phase scale")
    # Distinct SU(3) angles with determinant one.
    x, y, z = -.17, .04, .13
    jac = ((sin(z)-sin(x))*(cos(y)-cos(z))
           - (sin(z)-sin(y))*(cos(x)-cos(z)))
    check(abs(jac) > 1e-4 and min(cos(x), cos(y), cos(z)) > 0,
          "complex trace submersion and curvature")
    print("PASS sign blocks, ellipsoids and trace phases")


def walls(name, roots, c, d, order, expected):
    # Coordinates are simple root phases in turns. The dual system swaps c and d.
    def orbit(x, y):
        seen, stack = set(), [(x, y)]
        while stack:
            u, v = stack.pop()
            if (u, v) not in seen:
                seen.add((u, v))
                stack.extend([(-u, v+d*u), (u+c*v, -v)])
        return seen

    dual = [(b, a) for a, b in roots]
    def polynomial(x, y):
        return math.prod(a*x+b*y for a, b in dual)

    for x, y in product((1, 2, 7, 10**6+1), repeat=2):
        points = orbit(x, y)
        assert len(points) == order and polynomial(x, y) % polynomial(1, 1) == 0
        assert {abs(polynomial(*p)) for p in points} == {polynomial(x, y)}

    def density(x, y):
        return math.prod((2*math.sin(math.pi*(a*x+b*y)))**2 for a, b in roots)

    grid = range(41)
    assert abs(math.fsum(density(i/41, j/41) for i, j in product(grid, repeat=2))
               / 41**2 - order) < 1e-11
    a, b = roots[-1]
    # Last root = highest in the simple cases. Sample both sides on the torus.
    centers = [(0, 0), (0, F(1, 13)), (F(1, 17), F(1, 19))]
    if c:
        centers.extend([(F(1, 2*a), F(1, 2*b)), (F(1, a), 0)])
    exponents = []
    for x, y in centers:
        exponent = 2+2*sum((u*x+v*y) % 1 == 0 for u, v in roots)
        def mass(h):
            return h*h*math.fsum(density(float(x)+h*i/8, float(y)+h*j/8)
                                  for i, j in product(range(-7, 8, 2), repeat=2))/64
        h = 2**-14
        measured = math.log2(mass(h)/mass(h/2))
        assert abs(measured-exponent) < 2e-4, (name, x, y, measured, exponent)
        exponents.append(exponent)
    assert tuple(exponents) == expected
    print(name, "|W|", order, "local exponents", exponents)


def profile():
    # Compare a dyadic lower sum to the integrated truncated power tail, including p=s.
    cases = 0
    for r, m in [(1, 1), (2, 2), (2, 3), (2, 4), (2, 6), (4, 10)]:
        D = r+2*m
        for alpha in map(F, ["0", "1/4", "1/2", "1", "2"]):
            s = r+2*m*alpha
            B = (s+D)/2
            if s < 2:
                assert 2+(2-s)/(B-1) == D/(B-1) > 2
                continue
            if s == 2:
                assert (r, alpha) in [(1, F(1, 2)), (2, 0)]
                continue
            # h_i=H*2^-i, eta^2=H^(D+s), H=2^(-s*8), last h=eta^(2/s).
            L = 8*D
            for i in range(L+1):
                logh = -8*s-i
                logt = -8*s+s*i/D
                logn = r*(logt-logh)
                assert logh <= logt <= 0
                assert 2*m*logt+logn+(2*r+2*m*alpha)*logh == -8*s*(D+s)
                assert D*logt == -8*s*(D+s)-s*logh
            # Select separated shells and round down to a binary side length.
            stride = int(D/s)+1
            selected = list(range(1, L, stride))
            assert s*stride > D
            for i in selected:
                logh = -8*s-i
                logt = -8*s+s*i/D
                side = int(logt-logh)
                logmass = r*(side+logh)+2*m*logt
                assert -r < logmass-D*logt <= 0
                budget = 2*m*logt+r*side+(2*r+2*m*alpha)*logh
                assert -r < budget+8*s*(D+s) <= 0
            assert max(min(abs(i-j) for j in selected) for i in range(L+1)) <= stride
            for offset in (0., -1/L, 1/L, -0.5, 0.5):
                u = offset*math.log(2)
                total = math.fsum(math.exp(-u*j) for j in range(L+1))
                integral = L if u == 0 else -math.expm1(-u*L)/u
                assert 0.7 < total/integral < 1.4
                cases += 1
    assert cases == 115
    print("profile comparisons", cases)


def product_quota():
    # Actual SU(2) Weyl mass ratio inside a cap, not a geometric replacement law.
    def cap(x):
        return (x-math.sin(2*x)/2)/math.pi
    n = 10**8+19
    tail = [cap(.5/4**j)/cap(.5) for j in range(7)]
    assert n*tail[-1] < 1
    T = [[n*x*y for y in tail] for x in tail]
    floor = [[int(x) for x in row] for row in T]
    total = live = 0
    for i, j in product(range(6), repeat=2):
        count = floor[i][j]-floor[i+1][j]-floor[i][j+1]+floor[i+1][j+1]
        assert count >= 0 and (count > 0) == (T[i][j] >= 1)
        if count:
            assert 4*count >= T[i][j]
            live += 1
        total += count
    assert total == n
    # A slow tail can destroy the positive floor margin even when T_00=2.
    assert 2-2*int(2*F(3, 5))+int(2*F(3, 5)**2) == 0
    # Isolated non-product input. Marginal expectations cannot replace the joint one.
    assert int(F(n)) - n == 0 and live == 15
    joint = ((3, 1), (1, 3))
    assert sum((-1)**(i+j)*joint[i][j] for i, j in product(range(2), repeat=2)) == 4
    assert all(sum(row) == 4 for row in joint)
    # Scale a zero-mass non-product perturbation independently of quota floors.
    for count in (99, 100, 101):
        augmented = [F(count, 4)+sign*3 for sign in (1, -1, -1, 1)]
        assert sum(augmented) == count and min(augmented) >= F(3*count, 16)
        assert sum(sign*m for sign, m in zip((1, -1, -1, 1), augmented)) == 12
    print("SU2 x SU2 quota total, live", total, live)


def endpoints():
    for x in (2**-5, 2**-10, 2**-15):
        angle_cost = x
        trace_cost = 4*math.sin(x/2)**2
        assert .999 < trace_cost/angle_cost**2 <= 1
    # SU(2) resonance at rational regular angles and both singular endpoints.
    n = math.lcm(3, 5, 7)
    for b in (3, 5, 7):
        assert abs(math.sin((2*n+1)*math.pi/b)/math.sin(math.pi/b)-1) < 1e-12
    assert (-1)**(2*n)*(2*n+1) == 2*n+1
    # Two components at unit separation, including exact balance and both signs.
    for j in range(1, 8):
        eta = F(1, 2**j)
        half = 2**(j+1)
        for excess in range(-2, 3):
            first = half+excess
            tau = F(first-(2*half-first), 2*half)
            assert abs(tau) <= eta
            # The first diagonal entry determines the entire coupling.
            costs = []
            for stay in range(half+1):
                cross1, cross2 = first-stay, half-stay
                if 0 <= cross1 <= half:
                    costs.append(F(cross1+cross2, 2*half))
            assert min(costs) == abs(tau)/2
            assert all(cost > 0 for cost in costs) == (tau != 0)
    for D in (3, 6, 8, 10, 14):
        for p in (1, F(D, 2), D-1, D, 2*D):
            exponent = min(F(2, D), F(1, D)+F(1, p))
            assert (F(1, p) < exponent) == (2*p > D)
            assert (F(1, p) == exponent) == (2*p == D)
    print("rank one, O(2) determinant and component crossover OK")


def induction():
    # D_14 = C_7 semidirect C_2, sections 1 and s. Elements s^i r^j.
    # The nontrivial C_7 character induces diag(z^j,z^-j) with swapped rows on sH.
    z = cmath.exp(2j*math.pi/7)
    for seed in range(7):
        weights = [[(seed+3*i+j*j+2*j) % 11+1 for j in range(7)] for i in range(2)]
        total = sum(map(sum, weights))
        for freq in (1, 2, 3):
            a, b = [[sum(w*z**(sign*freq*j) for j, w in enumerate(row))/total
                     for sign in (1, -1)] for row in weights]
            # Full matrix [[a[0], b[1]], [b[0], a[1]]]. Largest singular value.
            norm2 = abs(a[0])**2+abs(b[0])**2
            op = math.sqrt(norm2+abs(a[0].conjugate()*b[1]+b[0].conjugate()*a[1]))
            # Assemble independently by reducing the product
            # (s^i r^j) s^column to the chosen section times a rotation.
            matrix = [[0j]*2 for _ in range(2)]
            for i, j, col in product(range(2), range(7), range(2)):
                rotation = j*(-1)**col % 7
                matrix[i ^ col][col] += weights[i][j]*z**(freq*rotation)/total
            for row, expected in zip(matrix, ((a[0], b[1]), (b[0], a[1]))):
                assert max(abs(x-y) for x, y in zip(row, expected)) < 1e-12
            for row, block in zip(weights, (matrix[0][0], matrix[1][0])):
                mass = sum(row)/total
                conditional = sum(w*z**(j*freq) for j, w in enumerate(row))/sum(row)
                assert abs(block-mass*conditional) < 1e-12
                assert abs(conditional) <= op/mass+1e-12
            # Frobenius norm bound and trace inversion for a nonscalar block.
            hs2 = sum(abs(v)**2 for row in matrix for v in row)
            assert hs2 <= 2*op**2+1e-12
            assert abs(matrix[0][0]+matrix[1][1]) <= 2*op+1e-12
    print("dihedral induced coset blocks OK")


def kloosterman():
    # Direct finite-field enumeration of the standard trace over prime fields.
    cases = 0
    for q, n in [(2, 7), (2, 3), (3, 4), (5, 3), (7, 2), (11, 2)]:
        totals = [0j]*q
        histogram = [0]*q
        for xs in product(range(1, q), repeat=n):
            exponent = sum(xs) % q
            histogram[exponent] += 1
            totals[math.prod(xs) % q] += cmath.exp(2j*math.pi*exponent/q)
        assert sum(histogram) == (q-1)**n and len(set(histogram[1:])) == 1
        assert histogram[0]-histogram[1] == (-1)**n
        vals = [(-1)**(n-1)*v/q**((n-1)/2) for v in totals[1:]]
        assert abs(sum(vals)+q**(-(n-1)/2)) < 1e-11
        assert abs(sum(vals))/(q-1)/n <= math.sqrt(q)/(n*(q-1))
        cases += 1
    assert cases == 6
    print("prime field trace checks", cases)


def joint_ranks():
    # Use the SU(3) torus also in G2. The six short roots have phases
    # z_i and their inverses. The six long roots have phases z_i/z_j.
    def characters(x, y):
        z = [cmath.exp(1j*t) for t in (x, y, -x-y)]
        t = sum(z)
        sym = sum(z[i]*z[j] for i in range(3) for j in range(i, 3))
        adj = 2+sum(z[i]/z[j] for i, j in product(range(3), repeat=2) if i != j)
        assert abs(sym-t*t+t.conjugate()) < 1e-12
        assert abs(adj-(abs(t)**2-1)) < 1e-12
        short = sum(u+1/u for u in z)
        g7, g14 = 1+short, adj+short
        sp = z[:2]+[1/u for u in z[:2]]
        exterior = sum(sp[i]*sp[j] for i in range(4) for j in range(i))
        return t, sym, adj, sum(sp), exterior, g7, g14

    x, y, h = -.71, .13, 1e-5
    def derivative(i, j):
        plus, minus = characters(x+i*h, y+j*h), characters(x-i*h, y-j*h)
        return [(a-b)/(2*h) for a, b in zip(plus, minus)]

    dx, dy = derivative(1, 0), derivative(0, 1)
    for u, v in zip(dx[:2], dy[:2]):
        assert abs((u.conjugate()*v).imag) > 1e-4
    for u, v in zip(dx[2:], dy[2:]):
        assert max(abs(u.imag), abs(v.imag)) < 1e-9
        assert max(abs(u.real), abs(v.real)) > 1e-4
    for i in (3, 5):
        jac = (dx[i]*dy[i+1]-dy[i]*dx[i+1]).real
        assert abs(jac) > 1e-4
        if i == 3:
            assert abs(jac-8*sin(x)*sin(y)*(cos(x)-cos(y))) < 1e-8
    # Quotient SU(2)^2 -> first factor, compared to a faithful joint observation.
    assert F(2, 3+1) == F(1, 2) and F(2, 6+2) == F(1, 4)
    print("PASS SU3, USp4 and G2 single and joint character minors")


def coefficient_minors():
    # Differentiate prod(1-u_j z+z^2) by omitting one factor and multiplying by -z.
    def jacobian(u):
        rows = []
        for j in range(len(u)):
            coeff = [-1]
            for i, x in enumerate(u):
                if i != j:
                    coeff = [a-x*b+c for a, b, c in zip(
                        coeff+[0, 0], [0]+coeff+[0], [0, 0]+coeff)]
            rows.append(coeff[:len(u)])
        return rows

    def det(matrix):
        a = [list(map(F, row)) for row in matrix]
        value = F(1)
        for i, row in enumerate(a):
            # Leading minors on these grids are Vandermondes as well.
            value *= row[i]
            if not row[i]:
                return F(0)
            for j in range(i+1, len(a)):
                scale = a[j][i]/row[i]
                a[j] = [x-scale*y for x, y in zip(a[j], row)]
        return value

    for g in range(1, 9):
        u = [F(2*i-g, g) for i in range(g)]
        matrix = jacobian(u)
        for k in range(1, g+1):
            vand = prod(u[j]-u[i] for j in range(k) for i in range(j))
            assert abs(det([row[:k] for row in matrix[:k]])) == vand
        if g > 1:
            assert det(jacobian([u[1]]+u[1:])) == 0
    for genera, rank, denominator in [((2, 3), 2, 33), ((2, 3), 5, 36),
                                      ((2, 2), 4, 24), ((3,), 3, 24)]:
        D = sum(g*(2*g+1) for g in genera)
        assert D+rank == denominator and (1+F(rank, D))/(D+rank) == F(1, D)
    print("PASS exact partial coefficient minors through genus eight and joint powers")


def jacobian_traces():
    # t includes the bad parameters only for the complete character-sum identity.
    for q in (11, 13, 17):
        residues = {x*x % q for x in range(1, q)}

        def chi(x):
            return 0 if x % q == 0 else (1 if x % q in residues else -1)

        roots = [(0, 1, 2, 3), (1, 2, 3, 4), (0, 1, 2, 4, 5, 6)]
        factors = [[chi(prod(x-a for a in s)) for x in range(q)] for s in roots]
        traces = [[-sum(v*chi(x-t) for x, v in enumerate(f)) for t in range(q)]
                  for f in factors]
        good = set(range(q)).difference(*roots)
        conductor = q-len(good)-1
        for i, j in product(range(len(roots)), repeat=2):
            f, g = factors[i], factors[j]
            a, b = traces[i], traces[j]
            assert sum(a) == 0
            assert sum(x*y for x, y in zip(a, b)) == q*sum(x*y for x, y in zip(f, g))-sum(f)*sum(g)
            assert all(a[t]**2 <= len(roots[i])**2*q for t in good)
            if i != j:
                assert sum(a[t]*b[t] for t in good)**2 <= (conductor*len(roots[i])*len(roots[j]))**2*q**3
    print("PASS integer Jacobian trace sums with shared roots and repeated genera")


def arithmetic_powers():
    g = 2
    D = g*(2*g+1)
    assert D == 10 and (2*g+1)-2 == 3
    for inv, target in [(F(1, 10), (F(1, 10),)*3),
                        (F(1, 20), (F(3, 40), F(21, 220), F(11, 120))),
                        (F(0), (F(1, 20), F(1, 11), F(1, 12)))]:
        assert tuple((1+k*inv)/(D+k) for k in (D, 1, 2)) == target
    assert F(2, D)/2 == F(1, 10)  # critical power, log exponent remains 1/D
    assert F(2, 14+1)/2 == F(1, 15)
    print("PASS genus-two and exceptional Kloosterman exponents")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    base = [(1, 0), (0, 1)]
    walls("SU2 x SU2", base, 0, 0, 4, (6, 4, 2))
    walls("SU3", base+[(1, 1)], 1, 1, 6, (8, 4, 2, 4, 8))
    walls("USp4", base+[(1, 1), (2, 1)], 2, 1, 8, (10, 4, 2, 4, 6))
    walls("G2", base+[(1, 1), (2, 1), (3, 1), (3, 2)], 3, 1, 12, (14, 4, 2, 4, 8))
    profile()
    critical_cells()
    exact_walk()
    coefficient_minors()
    jacobian_traces()
    product_quota()
    endpoints()
    induction()
    joint_ranks()
    arithmetic_powers()
    kloosterman()
    spectral_checks()
    signs_and_geometry()
    rates()
    for factors, fixed in ((2, False), (3, False), (4, False), (4, True)):
        quotas(factors, fixed)
    envelopes()
    print("PASS all finite certificates (0 failures)")
