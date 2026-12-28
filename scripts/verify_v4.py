"""Exact finite checks of the v4 tail, observation and rounding arguments."""
import ast
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import re


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def rank_one(count):
    # Powers of eta at 33 points between the moving block endpoints.
    for i in range(1, 32):
        s = 1 + Q(i, 32)
        alpha = (s-1)/2
        for j in range(33):
            t = Q(j, 32)*2/(3+s)
            a = (2-3*t)/s
            cells = t-a
            cost = t + cells/2 + (1+alpha)*a
            mass = cells + a + 2*t
            require(0 <= t <= a <= 2/s and cost == 1, "rank-one budget")
            require(mass == 2-s*a and mass == 3*t, "rank-one mass")
            require((mass == 0) == (j == 0) and (t == a) == (j == 32), "endpoints")
            # Completing the square against the buffer M (unit prefactor).
            for x in (Q(0), Q(1, 2), Q(1), Q(2)):
                require(x-x*x <= Q(1, 4), "buffer maximum")
            count["fractional"] += 1

    # Base-two log lengths are integers. Independently count shells surviving
    # each of the constraints R <= 1/a, R >= a/eta, R >= eta^2/a^2.
    for L in range(2, 65, 2):
        eta = Q(1, 2**L)
        for j in range(L//2, 2*L+1):
            a = Q(1, 2**j)
            shells = sum(i >= L-j and i >= 2*j-2*L for i in range(j+1))
            left, right = a/eta**2, eta/a**2
            require((left <= right) == (a <= eta), "switch direction")
            require((left == right) == (j == L), "switch location")
            require(2**(shells-1) == min(left, right), "buffer width")
            # Suppress fixed chart constants. Round k down to a power of two.
            t = min(1, eta/a)
            require(t**3*a/eta**2 == min(left, right), "angular localization")
            target = (eta*shells/(t*a))**2
            k = 1
            while 2*k <= target:
                k *= 2
            goal = eta**2*shells**2/a
            require(k <= target < 2*k and k*t*t*a <= goal < 2*k*t*t*a, "enlargement")
            # Square to remove sqrt(k). Count all packet scales above cutoff.
            levels = 0
            while 16**levels*eta**2*k <= t**4:
                levels += 1
            require(shells <= 8*levels <= 8*shells, "packet depth")
            gap2 = eta**2*t**2*k*levels**2
            require(goal**2/128 <= gap2 <= goal**2, "packet excess")
            count["switch"] += 1


def sine_packets(count):
    # Atomic half-packets on the rational unit circle. Check cancellation
    # after translation without using floating-point trigonometry.
    def point(t):
        return (1-t*t)/(1+t*t), 2*t/(1+t*t)

    for level in range(3, 15):
        t = Q(1, 2**level)
        X, Y = point(t)
        for j in range(6, 15):
            h = t/2**j
            x, y = point(h)
            u, v = point(7*h/4)
            ratio = y/v
            require(0 < ratio < Q(4, 5), "half-packet balance")
            for sign in (-1, 1):
                right = (Y*x+sign*X*y)-ratio*(Y*u+sign*X*v)
                left = (Y*x-sign*X*y)-ratio*(Y*u-sign*X*v)
                require(right == left and right >= Y/5, "translated sine moment")
                require((Y*x+sign*X*y) != (Y*x-sign*X*y), "missing second bump")
                count["sine"] += 1


def rank(matrix):
    rows = [list(map(Q, row)) for row in matrix]
    n = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(n, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[n], rows[pivot] = rows[pivot], rows[n]
        for row in rows[n+1:]:
            ratio = row[col]/rows[n][col]
            row[:] = [x-ratio*y for x, y in zip(row, rows[n])]
        n += 1
    return n


def joint(count):
    for r in range(1, 10):
        for k in range(1, r+1):
            # The matrix at width zero has a negative definite x block.
            jac = [[(i+1)**j for j in range(r)] for i in range(k)]
            matrix = [[-1-int(i == j) for j in range(r)] +
                      [row[i] for row in jac] for i in range(r)]
            matrix += [row + [0]*k for row in jac]
            require(rank(matrix) == r+k, "joint Hessian")
            matrix[-1] = [0]*(r+k)
            require(rank(matrix) < r+k, "lost submersion")
            count["hessian"] += 1
            for m in sorted({0, 1, r, r*(r-1)//2, r*r}):
                D = r+2*m
                if D < 2:
                    continue
                low, high = Q(2, D), Q(2, D+k)
                for i in range(17):
                    h = low + (high-low)*i/16
                    width = Q(2, k) - h*D/k
                    # Stationary integration in r+k variables and k/2 prefactor.
                    fourier = (r+k)*h/2 + k*(width-h)/2
                    require(fourier+m*h == 1 and 0 <= width <= h, "moment")
                    mass = k*width
                    require(mass == 2-D*h, "image mass")
                    require((width == h) == (i == 16), "cutoff")
                    require((1-Q(D, 2) < 0) == (D > 2), "quadratic series")
                    if m >= r:
                        require(1-r*h > 0 and 1-mass > 0, "sample margins")
                    for p in (1, D, D+1, 2*D):
                        exponent = p*h+mass
                        require(min(p*low, (p+k)*high) <= exponent <=
                                max(p*low, (p+k)*high), "integrated tail")
                        require((p*low == (p+k)*high) == (p == D), "critical sum")
                    count["joint"] += 1

    # Exact discrete Fubini: representatives need not be Haar distributed.
    for size in (37, 71, 127):
        for radius in range(1, 6):
            def hits(x):
                return sum((x-y+radius) % size <= 2*radius for y in sites)
            for sites in ([0]*size, [i*i % size for i in range(size)]):
                values = [hits(x) for x in range(size)]
                require(sum(values) == (2*radius+1)*len(sites), "total incidences")
                require(2*sum(v <= 2*(2*radius+1) for v in values) >= size,
                        "good centers")
                count["centers"] += 1


def transfers(count):
    u, v, w = 2, -1, 3
    for delay, i, j in product(range(1, 6), range(8), range(8)):
        a = [Q(3, 4), Q(1, 2)]
        old = [Q(1, 2), Q(1, 4)]
        # Evaluate Walsh details at all four sites, then apply outgoing
        # signed measures separately. Each uniform site has weight 1/4.
        total = 0
        for x, y in product((-1, 1), repeat=2):
            f, g = a[0]+x, a[1]+y
            total += (u*x+v*y+w*x*y)*f*g
            if j >= delay:
                total -= u*x*f*(old[1]+y)
            if i >= delay:
                total -= v*y*(old[0]+x)*g
        expected = u*(a[1]-(j >= delay)*old[1])+v*(a[0]-(i >= delay)*old[0])+w
        require(total/4 == expected, "two-factor transfer")
        if (delay, i, j) == (2, 4, 3):
            require(expected == Q(13, 4), "worked value")
        count["transfers"] += 1


# Only elementary arithmetic from the typeset table is accepted.
def rational(expr, env):
    def value(node):
        if isinstance(node, ast.Name):
            return env[node.id]
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return Q(node.value)
        if isinstance(node, ast.BinOp):
            x, y = value(node.left), value(node.right)
            if isinstance(node.op, ast.Add):
                return x+y
            if isinstance(node.op, ast.Mult):
                return x*y
            if isinstance(node.op, ast.Div):
                return x/y
            if isinstance(node.op, ast.Pow) and y == 2:
                return x*x
        raise AssertionError(expr)
    return value(ast.parse(expr.replace("2(", "2*(").replace("^", "**"), mode="eval").body)


def table(tex):
    block = tex.split(r"\label{centralimages}")[1].split(r"\end{array}")[0]
    lines = re.sub(r"\s+", "", block.split(r"\hline")[1].replace("\\ ", "")).split(r"\\")
    require(len(lines) == 4, "central rows")
    cases = 0
    for i, line in enumerate(lines):
        label, *powers = line.split("&")
        symp, separating = divmod(i, 2)
        name = (r"S^1\Sp(2g)" if symp else r"\mathrmU(n)")
        require(label == name+"," + (r"\mathrm{joint}" if separating else r"\mathrm{tr}"),
                "observation label")
        for n in range(2, 11):
            g = n-1
            # Count positive roots directly, using rank n in both families.
            roots = sum(1 for j in range(n) for _ in range(j))
            if symp:
                roots = g + sum(2 for j in range(g) for _ in range(j))
            D, k = n+2*roots, n if separating else 2
            for p in (D+1, 2*D, 5*D):
                # The unused family variable must not alias the true rank.
                env = dict(g=Q(g), d_g=Q(1+g*(2*g+1))) if symp else dict(n=Q(n))
                env["p"] = Q(p)
                actual = [rational(s, env) for s in powers]
                endpoint = Q(2, D+k)
                expected = [D, k, Q(2, D), endpoint+Q(2-D*endpoint, p), endpoint]
                require(actual == expected, line)
                cases += 1
    return cases


# Require each printed identity in its own section. Mutate one at a time.
FRAGMENTS = {
    "tails": [
        (r"1<s<2&\eta^{2/s}&\eta^{2/(3+s)}&\eta^2a^{-s}", "3+s", "3-s"),
        (r"s=1,\ D=3&\eta^2&\sqrt\eta", r"\sqrt\eta", r"\eta"),
        (r"(\eta^2/a)(1+\log\min\{a/\eta^2,\eta/a^2\})^2", r"\min", r"\max"),
        (r"(\eta^2/a)(1+\log\min\{a/\eta^2,\eta/a^2\})^2", ")^2", ")"),
        (r"1<s<2&\eta^{2/s}&\eta^{2/(3+s)}&\eta^2a^{-s}", "-s", "-2"),
        (r"b_h(y)=h^{-1}(p(y/h)-c_h q(y/h)),\qquad "
         r"c_h=\frac{\int p(u)\sin(hu)\,du}{\int q(u)\sin(hu)\,du}",
         r"q(u)\sin", r"q(u)\cos"),
        (r"a=\eta$, where $a/\eta^2=\eta/a^2", r"a=\eta$", r"a=\eta^2$"),
        (r"R\le c a/\eta", "a/", "a^2/"),
        (r"t=t_*\min(1,\eta/a)", r"\eta/a", r"a/\eta"),
        (r"Y=t^3a/(t_*^3\eta^2)", "t^3", "t^2"),
        (r"k\asymp(\eta J_1/(ta))^2", "ta", "a"),
        (r"c_1\eta/(t\sqrt k)", r"\sqrt k", "k"),
        (r"\sin x \sum_i\epsilon_i", r"\sin", r"\cos"),
    ],
    "images": [
        (r"h_0=\eta^{2/D'}", "2/", "1/"),
        (r"H_k=\eta^{2/(D'+k')}", "+", "-"),
        (r"Z\le C_T H_k", "H_k", "h_0"),
        (r"\Pr(Z>a)\le C_T\min\{1,\eta^2a^{-D'}\}", "-D'", "-k'"),
        (r"\Pr(Z>c_T a)\gg_T\eta^2a^{-D'}", "-D'", "-k'"),
        (r"For $D'=2$ one coupling gives the cutoff alone. For each $a>0$ "
         r"a possibly different coupling gives the probability bound at $a$. "
         r"For some inputs no coupling gives that bound for all $a$.",
         "a possibly different coupling", "the same coupling"),
        (r"For $D'=2$ use $\eta\sqrt L$", r"\sqrt L", "L"),
        (r"For $D'>2$ one coupling satisfies", ">2", r"\ge2"),
        (r"N\ge C_{K,T}/\eta$", r"/\eta", r"/\eta^2"),
        (r"\eta^{2(1+k'/p)/(D'+k')}", "k'/p", "D'/p"),
    ],
    "jointphase": [
        (r"\ell^{k/2}h^{r/2}", "k/2", "k"),
        (r"\ell_j^k=\eta^2 h^{-D}", "-D", "-r"),
        (r"Nh^r\gg N\eta^{2r/D}", "2r", "3r"),
        (r"N\ell_j^k\gg N\eta^{2k/(D+k)}", "D+k", "D-k"),
        (r"h^{-r}\ell_j^k", "-r", "-D"),
    ],
    "Two factors.": [
        (r"u(a_2(3)-a_2(1))+v(a_1(4)-a_1(2))+w", "-a_2", "+a_2"),
        (r"$-u a_2(1)$ and $-v a_1(2)$", "-v", "+v"),
        (r"(u,v,w)=(2,-1,3)$ and $(a_2(3),a_2(1),a_1(4),a_1(2)) "
         r"=(1/2,1/4,3/4,1/2)$ this is $13/4$", "13/4", "15/4"),
        (r"ab-a'b-ab'+a'b'", "+a'b'", "-a'b'"),
    ],
}


def printed(body, checks):
    for fragment, _, _ in checks:
        require(fragment in body, "missing " + fragment)


def mutations(tex):
    rejected = 0
    for section, checks in FRAGMENTS.items():
        marker = r"\label{" + section + "}" if section.isalpha() else section
        body = tex.split(marker)[1].split(r"\section{")[0]
        body = re.sub(r"\s+", " ", body)
        printed(body, checks)
        for fragment, old, new in checks:
            require(fragment in body and old in fragment, fragment)
            bad = body.replace(fragment, fragment.replace(old, new))
            try:
                printed(bad, checks)
            except AssertionError:
                rejected += 1
            else:
                raise AssertionError("surviving change " + fragment)
    start, block = tex.split(r"\label{centralimages}")
    for line in block.split(r"\hline")[1].split(r"\end{array}")[0].split(r"\\"):
        fields = line.split("&")
        for j in range(1, len(fields)):
            changed = fields.copy()
            changed[j] = changed[j].strip()+"+1"
            try:
                table(start+r"\label{centralimages}"+block.replace(line, "&".join(changed)))
            except AssertionError:
                rejected += 1
            else:
                raise AssertionError("surviving table mutation")
    return rejected


if __name__ == "__main__":
    tex = (Path(__file__).resolve().parents[1]/"paper/main.tex").read_text(encoding="ascii")
    tex = re.sub(r"(?<!\\)%.*", "", tex)
    counts = Counter(table=table(tex))
    for check in (rank_one, sine_packets, joint, transfers):
        check(counts)
    rejected = mutations(tex)
    print("PASS exact v4 cases:", sum(counts.values()), dict(counts))
    print("PASS rejected", rejected, "v4 manuscript mutations")
