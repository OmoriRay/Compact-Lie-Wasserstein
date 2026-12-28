"""Independent exact checks for Section 10. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import lcm, prod
from pathlib import Path
import re


def require(condition, message):
    if not condition:
        raise AssertionError(message)


# Simple reflections on the coroot lattice. Use B2 for the dual of C2.
CARTAN = {
    "A1": ((2,),),
    "A2": ((2, -1), (-1, 2)),
    "A3": ((2, -1, 0), (-1, 2, -1), (0, -1, 2)),
    "C2": ((2, -1), (-2, 2)),
    "G2": ((2, -1), (-3, 2)),
}
ROWS = {
    # Central dimension, simple factors, alpha, independent manifold dimension.
    r"T^2": (2, (), 1, 2),
    r"T^5": (5, (), 0, 5),
    r"\mathrm U(2)": (1, ("A1",), 0, 4),
    r"\mathrm U(3)": (1, ("A2",), Q(1, 2), 9),
    r"\mathrm U(4)": (1, ("A3",), 1, 16),
    r"S^1\Sp(4)": (1, ("C2",), 1, 11),
    r"T^1\times G_2": (1, ("G2",), Q(1, 4), 15),
    r"T^2\times\SU(2)\times\Sp(4)": (2, ("A1", "C2"), Q(3, 2), 15),
}


def coroots(name):
    matrix = CARTAN[name]
    indices = range(len(matrix))
    todo = [tuple(int(i == j) for i in indices) for j in indices]
    seen = set()
    while todo:
        v = todo.pop()
        if v in seen:
            continue
        seen.add(v)
        for i, row in enumerate(matrix):
            w = list(v)
            w[i] -= sum(a*b for a, b in zip(row, v))
            todo.append(tuple(w))
    positive = [v for v in seen if min(v) >= 0]
    require(len(seen) == 2*len(positive), name)
    return positive


ROOTS = {name: coroots(name) for name in CARTAN}


def dimension(name, weight):
    return prod(Q(sum(a*(b+1) for a, b in zip(root, weight)), sum(root))
                for root in ROOTS[name])


def degree(values):
    n = 0
    while len(set(values)) > 1:
        values = [y-x for x, y in zip(values, values[1:])]
        n += 1
    require(len(values) >= 2 and values[0] > 0, "insufficient differences")
    return n


def exponents():
    rows = {}
    for label, (c, factors, alpha, D) in ROWS.items():
        r = c + sum(len(CARTAN[f]) for f in factors)
        m = sum(len(ROOTS[f]) for f in factors)
        require(r+2*m == D, label + " root count")
        # On an interior ray scaled by j, multiply dimensions on all factors.
        dims = [prod(dimension(f, tuple(j*i for i in range(1, len(CARTAN[f])+1)))
                     for f in factors) for j in range(m+3)]
        require(all(d.denominator == 1 for d in dims), label + " integrality")
        require(degree(dims) == m, label + " Weyl degree")
        s = r + 2*alpha*m
        # Solve h^s t^D = eta^2 at t=1 and t=h. Average the endpoint
        # powers at inverse order halfway between 1/s and zero.
        low, high = Q(2, s), Q(2, s+D)
        rows[label] = (r, m, D, alpha, s, low, high, (low+high)/2)
    return rows


# Tie the printed expressions to the tested identities. Each pair specifies a
# required fragment and a single deliberate fault, applied in memory only.
FORMULAS = [
    (r"r=c+r_0", r"r=r_0"),
    (r"D=r+2m", r"D=r+m"),
    (r"s=r+2m\alpha", r"s=r+m\alpha"),
    (r"B=r+m(1+\alpha)", r"B=r+m\alpha"),
    (r"\Lambda=|n|^2+|\omega+\rho|^2-|\rho|^2", r"\Lambda=|\omega+\rho|^2-|\rho|^2"),
    (r"s=n+n(n-1)\alpha", r"s=n+n^2\alpha"),
    (r"s=g+1+2g^2\alpha", r"s=g+2g^2\alpha"),
    (r"\eta\min\{p,L\}", r"\eta\max\{p,L\}"),
    (r"\eta^{1/D+1/p}", r"\eta^{1/D+2/p}"),
    (r"\eta^{2/D}L^{1/D}", r"\eta^{2/D}L^{1/2}"),
    (r"\Pr(Z>v)\le C\exp(-b v/\eta)", r"\Pr(Z>v)\le C\exp(-b v)"),
    (r"\E(Z-v)_+\ll\eta e^{-b v/\eta}", r"\E(Z-v)_+\ll\eta e^{-b v}"),
    (r"\E(Z-bv)_+\gg\eta e^{-v/(2\eta)}", r"\E(Z-bv)_+\gg\eta e^{-v/\eta}"),
    (r"u=h_*e^{-p/2}/4", r"u=h_*e^{-p}/4"),
    (r"s\ge2&\eta^{2/s}&H&\eta^2a^{-s}", r"s\ge2&\eta^{1/s}&H&\eta^2a^{-s}"),
    (r"K=S^1&\eta^2&\eta L&(\eta^2/a)(1+\log(a/\eta^2))^2",
     r"K=S^1&\eta^2&\eta L&(\eta^2/a)(1+\log(a/\eta^2))"),
    (r"\E (Z-Ca)_+^2\ll\eta^2(1+\log(H/a))", r"\E (Z-Ca)_+^2\ll\eta^2"),
    (r"\E (Z-ba)_+^2\gg\eta^2(1+\log(H/a))", r"\E (Z-ba)_+^2\gg\eta^2"),
    (r"\min(1,(1+(aR)^{-1})M)", r"\min(1,(1+aR)M)"),
    (r"k\asymp(\eta J_0/a)^2", r"k\asymp\eta J_0/a"),
    (r"J_0=1+\log y", r"J_0=1+y"),
    (r"\max\{R_p(\eta),\Delta^{1/p}\}", r"\max\{R_p(\eta),\Delta\}"),
    (r"\max\{P_\eta(a),\Delta\}", r"\min\{P_\eta(a),\Delta\}"),
    (r"A_l=\max(1,l^{\alpha-1})", r"A_l=l^{\alpha-1}"),
    (r"d_\tau^{1+\alpha}", r"d_\tau^\alpha"),
    (r"N_{\min}(\eta)=\infty", r"N_{\min}(\eta)=1"),
    (r"\frac1{lA_l+B_\Gamma}", r"\frac1{A_l+B_\Gamma}"),
    (r"1/(2l-1)", r"1/(2l+1)"),
    (r"w_1\le1/3", r"w_1\le1/2"),
    (r"\theta^l", r"\theta^0"),
    (r"1-\eta B_\Gamma\le l w_1\le l\eta A_l", r"1-\eta B_\Gamma\le l\eta"),
    (r"\max\{R_p(\eta),R_p(\delta)\}", r"\min\{R_p(\eta),R_p(\delta)\}"),
    (r"1+f(x^{-1}g)-f(y^{-1}g)", r"1+f(x^{-1}g)+f(y^{-1}g)"),
    (r"(\eta^2+\delta^2)^{1/2}", r"(\eta^2-\delta^2)^{1/2}"),
]


def printed(section, rows):
    compact = re.sub(r"\s+", "", section)
    for fragment, _ in FORMULAS:
        require(re.sub(r"\s+", "", fragment) in compact, fragment)
    table = section.split(r"\subsection{Examples with central frequencies}")[1]
    lines = [s.strip().removesuffix(r"\\") for s in table.splitlines()
             if "&" in s and r"\hline" not in s]
    require(len(lines) == len(rows), "mixed table size")
    for line, (label, expected) in zip(lines, rows.items()):
        name, *fields = line.split("&")
        require(name == label and tuple(map(Q, fields)) == expected, label)


def mutations(section, rows):
    printed(section, rows)
    faults = list(FORMULAS)
    for line in section.splitlines():
        fields = line.strip().removesuffix(r"\\").split("&")
        if fields[0] in rows:
            for j in range(1, len(fields)):
                bad = fields.copy()
                bad[j] = str(Q(fields[j])+1)
                faults.append(("&".join(fields), "&".join(bad)))
    for old, new in faults:
        require(old in section, old)
        try:
            printed(section.replace(old, new), rows)
        except AssertionError:
            continue
        raise AssertionError("surviving mutation: " + new)
    return len(faults)


def lattice_and_blocks(count):
    for n in range(2, 6):
        for a in product(range(4), repeat=n-1):
            # Recover U(n) highest weights from SU(n) differences and
            # scalar frequency. A diagonal kernel acts trivially iff integral.
            base = [sum(a[i:]) for i in range(n)]
            for z in range(-2*n, 2*n+1):
                shift = Q(z-sum(base), n)
                weights = [x+shift for x in base]
                integral = all(x.denominator == 1 for x in weights)
                require(integral == ((z-sum((i+1)*v for i, v in enumerate(a))) % n == 0),
                        "central congruence")
                require(sum(weights) == z, "scalar action")
                if integral:
                    d = prod(Q(weights[i]-weights[j]+j-i, j-i)
                             for j in range(n) for i in range(j))
                    require(d.denominator == 1, "unitary dimension")
                    if n <= 4:
                        require(d == dimension("A"+str(n-1), a), "Weyl product")
                    if not any(a):
                        require(d == 1 and z % n == 0, "determinant line")
                count["lattice"] += 1
    for g in range(1, 10):
        roots = {(i, j, sign) for j in range(g) for i in range(j) for sign in (-1, 1)}
        require(1+g+2*(len(roots)+g) == 1+g*(2*g+1), "scalar symplectic group")
        for a in product(range(2), repeat=g):
            scalar = (-1)**sum(sum(a[i:]) for i in range(g))
            for z in (0, 1):
                require((scalar*(-1)**z == 1) == ((z+sum(a[::2])) % 2 == 0),
                        "symplectic kernel")
                count["lattice"] += 1
    for c, factors, a in product(range(1, 6), [(), *[(f,) for f in ROOTS],
                                              ("A1", "C2")], map(Q, ("0", "1/4", "1/2", "1", "3/2", "2"))):
        r = c + sum(len(CARTAN[f]) for f in factors)
        m = sum(len(ROOTS[f]) for f in factors)
        D, s = r+2*m, r+2*m*a
        B = r+m*(1+a)
        require(D+s == 2*B, "smoothing balance")
        if s == 1:
            require(B == D == 1, "circle exception")
            continue
        if s == 2:
            require(m*a == 0 and r == 2, "borderline multiplier")
        for j in range(17):
            # Exact powers of eta. Interpolate the location t from 1 to H.
            t = Q(j, 16)/B
            h = (2-D*t)/s
            cells = r*(t-h)
            mass = 2*m*t + cells + r*h
            budget = m*t+cells/2+(r+m*a)*h
            require(0 <= t <= h and budget == 1 and mass == 2-s*h, "moving cells")
            require(mass == D*t and mass >= 0, "Haar exponent")
            for p in (1, s, s+1, 2*s):
                cost = h*p+mass
                lo, hi = 2*p/s, (D+p)/B
                require(min(lo, hi) <= cost <= max(lo, hi), "p-cost")
                require((lo == hi) == (p == s), "critical order")
                require((lo < hi) == (p < s), "dominant endpoint")
            count["blocks"] += 1


def tails(count):
    # Work in base two for logarithmic comparisons. Shell L2 squares have
    # a geometric sum, while the order-two stop loss counts all scales.
    for L in range(2, 49):
        eta = Q(1, 2**L)
        # Truncate a geometric tail at L. Sum stop losses directly and
        # compare p-th moments with layer increments and the sharp scales.
        atom = [2**(L-i-1) for i in range(L)] + [1]
        require(sum(atom) == 2**L, "probability")
        for p in (1, 2, L, 2*L):
            moment = sum(w*i**p for i, w in enumerate(atom))
            require(moment == sum((i**p-(i-1)**p)*2**(L-i) for i in range(1, L+1)),
                    "circle layers")
            scale = min(p, L)
            require(2**(L-scale)*scale**p <= moment <= 2**L*(2*scale)**p,
                    "circle moment transition")
        for j in range(L+1):
            require(sum(eta**2 / 2**i for i in range(j, L+1)) <= 2*eta**2 / 2**j,
                    "circle residual energy")
            require(sum((2**i*eta)**2 * Q(1, 4**i) for i in range(j+1))
                    == (1+j)*eta**2, "quadratic tail truncation")
            loss = sum(w*max(i-j, 0) for i, w in enumerate(atom))
            require(loss == 2**(L-j)-1, "exponential stop loss")
            count["shells"] += 1
        for j in range(L+L.bit_length()):
            a = eta**2 * 2**j
            J = 1+j
            goal = eta**2 * J**2 / a
            target = (eta*J/a)**2
            k = 1
            while 2*k <= target:
                k *= 2
            require(k <= target < 2*k, "rounding")
            # Square the amplitude and scale inequalities to avoid radicals.
            require(k*a <= goal < 2*k*a, "interval enlargement")
            require(goal**2/2 < eta**2*k*J**2 <= goal**2, "packet mass")
            levels = 1
            while 16**levels*k*eta**2 <= 1:
                levels += 1
            require(J <= 8*levels and levels <= J, "packet depth")
            count["packets"] += 1
        for j in range(L+1):
            M = Q(1, 2**j)
            # a = 2^-L. Sum the squared low-shell contributions to the
            # buffer bound, dropping the harmless +1 for aR <= 1.
            for s in range(1, 7):
                terms = [2**(s*i)*min(1, M*2**(L-i)) for i in range(L+1)]
                if s == 1:
                    require(sum(terms) == 2**(L-j)-1+(j+1)*2**(L-j), "middle shells")
                else:
                    require(sum(terms) <= 2*M*2**(s*L), "buffer power")
                count["shells"] += 1
    # Signed translations: all nonzero autocorrelations cancel in pairs.
    u = v = [1]
    for j in range(10):
        for shift in range(len(u)):
            total = sum(x*y for w in (u, v) for x, y in zip(w, w[shift:]))
            require(total == (2*len(u) if shift == 0 else 0), "sign polynomial")
            count["correlations"] += 1
        u, v = u+v, u+[-x for x in v]


def matching(count):
    # Four positions on a cycle, three units on each side, with repetitions.
    samples = list(combinations_with_replacement(range(4), 3))
    for left, right, radius in product(samples, samples, range(3)):
        edges = [[min(abs(i-j), 4-abs(i-j)) <= radius for j in right] for i in left]
        cost = min(sum(not edges[i][j] for i, j in enumerate(perm))
                   for perm in permutations(range(3)))
        deficit = max(sum(mask)-sum(any(mask[i] and row[i] for i in range(3))
                                   for row in zip(*edges))
                      for mask in product((0, 1), repeat=3))
        require(cost == deficit, "matching dual")
        count["matchings"] += 1


def components(count):
    # Character degrees for cyclic quotients, S3, A4 and S4.
    for degrees in [[1]*n for n in range(1, 13)] + [[1, 1, 2], [1, 1, 1, 3], [1, 1, 2, 3, 3]]:
        l = sum(x*x for x in degrees)
        for alpha in range(4):
            A = max(Q(d)**(alpha-1) for d in range(1, l+1))
            B = sum(d**(1+alpha) for d in degrees[1:])
            threshold = 1/(l*A+B)
            require((1-threshold*B)/l == threshold*A, "sample obstruction")
            require(A == max(1, Q(l)**(alpha-1)), "induction factor")
            if alpha == 1:
                require(threshold == Q(1, 2*l-1), "normalized threshold")
            count["components"] += 1
    for a, b, c in product(range(1, 10), repeat=3):
        period = lcm(a, b, c)
        require(all((period*power) % n == 0 for n in (a, b, c) for power in (1, 2, 7)),
                "phase recurrence")
        count["periods"] += 1
    for n in range(1, 33):
        for k in range(n+1):
            w = Q(k, n)
            tolerance = max(abs(2*w-1), w)
            require((tolerance <= Q(1, 3)) == (3*k == n), "O(2) threshold")
            delta = abs(w-Q(1, 2))
            require(delta == 1-min(w, Q(1, 2))-min(1-w, Q(1, 2)), "component TV")
            for p in range(1, 7):
                require(2**p*delta == abs(2*w-1)*2**(p-1), "gap cost")
            for P in (Q(0), Q(1, 3), Q(1)):
                require(2*max(delta, P-delta) >= max(delta, P), "tail with surplus")
            count["components"] += 1


def stability(count):
    for d in range(2, 10):
        # Cyclic permutation conjugates the two diagonal sign matrices.
        # Their difference has operator norm two.
        x = [-1]+[1]*(d-1)
        y = x[1:]+x[:1]
        for z, scale in product(range(-3, 4), repeat=2):
            error = [Q(scale, 7)*(a-b) for a, b in zip(x, y)]
            require(sum(error) == 0 and max(map(abs, error)) == Q(2*abs(scale), 7),
                    "traceless translates")
            require(sum((z+e)**2 for e in error) == d*z*z+sum(e*e for e in error),
                    "orthogonal split")
            count["splits"] += 1


if __name__ == "__main__":
    source = (Path(__file__).resolve().parents[1] / "paper/main.tex").read_text(encoding="ascii")
    section = source.split(r"\label{general}")[1].split(r"\appendix")[0]
    section = re.sub(r"(?<!\\)%.*", "", section)
    rows = exponents()
    rejected = mutations(section, rows)
    counts = Counter(rows=len(rows))
    for verify in (lattice_and_blocks, tails, matching, components, stability):
        verify(counts)
    print("PASS exact v3 cases:", sum(counts.values()), dict(counts))
    print("PASS rejected", rejected, "manuscript mutations")
