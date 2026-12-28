"""Exact finite checks for Explicit bounds for minimal log discrepancies.

Run with Python 3.9 or later. All arithmetic uses integers and fractions.
Dimensions below come from explicit coordinate descriptions. No point
counting is used to infer geometric dimension. The general termination
proof and the geometric theorems are outside the scope of these tests.
"""

from collections import Counter
from fractions import Fraction as Rat
from itertools import product
from math import ceil, comb, gcd


def require(truth, *why):
    if not truth:
        raise AssertionError(why)


def dot(a, b):
    require(len(a) == len(b), "shape")
    return sum(x * y for x, y in zip(a, b))


def check_frobenius():
    """Count free coordinates and test the triangular coefficient change."""
    counts = Counter()
    for p in (2, 3, 5, 7):
        for j in range(1, 8):
            for m in range(1, 60):
                # t^(pj) X = Y^p to length n=pj+m
                n = p * j + m
                free_x = set(range(m, n))
                y_source = {}
                for i in range(j, n):
                    a = p * (i - j)
                    if a < m:
                        y_source[a] = i
                rho_x = n - len(free_x) - len(y_source)
                rho_y = j
                total_dimension = len(free_x) + n - j
                codim = 2 * n - total_dimension
                require(rho_x == m - (m + p - 1) // p, "X projection")
                require(codim == j + m, "joint cost")
                require(rho_x + j + len(y_source) == codim, "freeze X")
                require(rho_y + m == codim, "freeze Y")
                counts["prefix graphs"] += 1
                counts["sparse X"] += rho_x > 0
            # In u^p + t^j u the substitution u -> u + sum z_a t^a
            # changes coefficient j+a by z_a and at most an earlier z_b^p.
            length = 3 if p <= 5 else 2
            levels = list(range(j + 1, j + 1 + length))
            images = set()
            for vec in product(range(p), repeat=length):
                out = Counter()
                for a, z in zip(levels, vec):
                    out[p * a] += z**p
                    out[j + a] += z
                    require(p * a > j + a, "delay")
                images.add(tuple(out[j + a] % p for a in levels))
            require(len(images) == p**length, "triangular substitution")
            counts["triangular values"] += len(images)
    return counts


def strip_prime(m, p):
    while m % p == 0:
        m //= p
    return m


def check_additive():
    """Check the Artin-Schreier maximum and its power-of-p threshold."""
    counts = Counter()
    for p in (2, 3, 5, 7):
        for m in range(1, 401):
            # t^(-m) - (x^p-x) after removing successive divisible poles
            residual = Counter({-m: 1})
            a = m
            while a % p == 0:
                a //= p
                residual[-p * a] -= 1
                residual[-a] += 1
            terms = {i: c % p for i, c in residual.items() if c % p}
            require(terms == {-strip_prime(m, p): 1}, "pole remains")
            power = 1
            while power < m:
                power *= p
            require((p * m + min(terms) >= p * m - 1) == (power == m))
            counts["pole reductions"] += 1
            counts["powers"] += power == m
        # Independent exhaustive check over F_p of possible negative parts.
        for m in range(1, 10):
            best = 0
            for z in product(range(p), repeat=m // p):
                residual = Counter({-m: 1})
                for n, b in enumerate(z, 1):
                    residual[-p * n] -= b**p
                    residual[-n] += b
                order = min((i for i, b in residual.items() if b % p), default=0)
                best = max(best, p * m + order)
                counts["exhaustive principal parts"] += 1
            require(best == p * m - strip_prime(m, p), p, m, best)
    return counts


def check_weak_strict():
    """Test rounding, period increments and an example without DCC."""
    counts = Counter()
    for q in (1, 2, 3, 5, 7, 10):
        for n in range(67):
            target = Rat(n, 11)
            for z in range(-3, 55):
                g = Rat(z, q)
                require((g >= target) == (z >= ceil(q * target)))
                require((g > target) == (z >= q * target // 1 + 1))
                counts["target comparisons"] += 2
    # Graph of v(t^a X^b) >= M, all a,M. Test both strict and weak
    # implications and pump/discard using periods (0,b,1).
    for slope, num, den, start, w in product(
        range(1, 9), range(1, 7), range(1, 6), range(5), range(9)
    ):
        gain_step = num * slope - den
        deficit = w - num * start
        copies = (
            0
            if deficit <= 0
            else (ceil(Rat(deficit, gain_step)) if gain_step > 0 else None)
        )
        brute = next(
            (m for m in range(12) if num * (start + slope * m) - den * m >= w), None
        )
        require(copies == brute, "period minimum")
        counts["period profiles"] += 1
        counts["zero increments"] += gain_step == 0

    # Failure of a uniform target with strictly decreasing exponents.
    def gain(m, q):
        return (q + 1) * m - 2 * q * ((m + 1) // 2)

    for q in range(1, 101):
        weak = next(m for m in range(2 * q + 3) if gain(m, q) >= 2 * q)
        strict = next(m for m in range(2 * q + 3) if gain(m, q) > 2 * q)
        require(weak == 2 * q and strict == 2 * q + 2)
        counts["decreasing sequences"] += 1
    return counts


def surface_bound(weights):
    """The regular surface bound (2) for a finite rational set."""
    if not weights:
        return 2
    weights = tuple(map(Rat, weights))
    require(min(weights) > 0)
    seen, stack = {Rat(0)}, [Rat(0)]
    while stack:
        cur = stack.pop()
        for weight in weights:
            new = cur + weight
            if new <= 2 and new not in seen:
                seen.add(new)
                stack.append(new)
    delta = min({Rat(1)} | {s - 1 for s in seen if s > 1})
    return 2 ** (4 + ceil(1 / delta) + ceil(2 / min(weights)))


def _surface_paths_for_denominator(q, counts):
    bound = surface_bound([Rat(1, q)])
    require(bound == 2 ** (4 + 3 * q))

    # Units of 1/q for pair data, integers for ambient discrepancy.
    def visit(s, left, pair, ambient, parents, floor, satellites):
        counts["paths"] += 1
        require(satellites <= s[0] - s[-1], "satellite charge")
        require(
            floor is None or pair[-1] >= floor,
            "restriction bound",
            s,
            pair,
            floor,
        )
        if len(pair) == 1 or pair[-1] < min(pair[:-1]):
            counts["record lows"] += 1
            require(ambient[-1] <= bound)
            require(floor is None, "free stage stopped a record")
        if pair[-1] < 0 or len(pair) == 8:
            return
        prev = len(pair) - 1
        for older in (None,) + parents:
            ps = (prev,) if older is None else (prev, older)
            for cur in range(1, min(left[a] for a in ps) + 1):
                remaining = left[:] + [cur]
                for a in ps:
                    remaining[a] -= cur
                f = floor
                if older is None:
                    new_a = pair[-1] + q - cur
                    new_k = ambient[-1] + 1
                    if s[-1] <= q:
                        f = max(pair[-1], floor or 0)
                        counts["free barriers"] += 1
                else:
                    require(cur <= q, "high satellite")
                    new_a = pair[-1] + pair[older] - cur
                    new_k = ambient[-1] + ambient[older]
                    counts["satellites"] += 1
                visit(
                    s + [cur],
                    remaining,
                    pair + [new_a],
                    ambient + [new_k],
                    ps,
                    f,
                    satellites + (cur if older is not None else 0),
                )

    for first in range(1, 2 * q + 1):
        visit([first], [first], [2 * q - first], [2], (), None, 0)


def check_surface_paths():
    """Enumerate free and satellite paths with the proximity inequalities."""
    counts = Counter()
    for q in (1, 2, 3, 4):
        _surface_paths_for_denominator(q, counts)
    require(counts["satellites"] > 0 and counts["free barriers"] > 0)
    return counts


def check_tame():
    """Check primitive quotient weights and exponents in sector comparisons."""
    counts = Counter()
    for r in range(1, 25):
        for a, b in product(range(1, r + 1), repeat=2):
            if gcd(gcd(a, b), r) != 1:
                continue
            for j, k in product(range(3), repeat=2):
                u, v = a + r * j, b + r * k
                g = gcd(u, v)
                s, t = u // g, v // g
                require(gcd(g, r) == 1)
                require((a * t - b * s) % r == 0, "inertia on residual ratio")
                # Pullbacks y1^i y2^j with equal character have integral
                # differences of normalized orders over this sector.
                groups = {}
                for i, h in ((1, 0), (0, 1), (0, 2), (2, 1), (1, 2), (3, 0)):
                    key = (a * i + b * h) % r
                    value = u * i + v * h
                    require(value % r == key)
                    groups.setdefault(key, []).append(value)
                for vals in groups.values():
                    require(min(vals) // g == min(val // g for val in vals))
                require(Rat(3 * s + 2 * t, r) == Rat(3 * u + 2 * v, r * g))
                counts["primitive reductions"] += 1
                counts["nontrivial gcd"] += g > 1
        if r < 3:
            continue
        # Generator with terms y_1^(s+nr) of common character s mod r.
        # Replace (1/r,1/r) by (2/r,2/r) and preserve terms of degree s.
        for s in range(1, r):
            for n in range(3):
                beta = s + n * r
                old = Rat(s, r) + 2
                new = Rat(2 * s, r) + 2
                old_def = old - Rat(beta, r)
                new_def = new - Rat(2 * beta, r)
                multiplier = old - new + Rat(beta, r)
                require(multiplier == old_def - new_def == n)
                if new_def > 0:
                    require(multiplier == 0 and new_def == old_def)
                if old_def > 0 and new_def <= 0:
                    counts["dropped terms"] += 1
                counts["sector rows"] += 1
    return counts


def monomial_step(k0, dim, cost, count, eta, common_denominator):
    """One step of the integer recursion (8) for feasible sizes."""
    d = ceil(2 * cost * (1 + k0) * (1 + Rat(2, eta))) + 1
    q0 = count * d**dim
    v0 = q0 + dim + count
    # The caller uses one variable. Higher steps can exceed physical memory.
    require(v0 <= 100, "symbolic iteration needed")
    size = (v0 * d) ** v0
    f = dim * cost * size
    t = f * (v0 + q0 + 1 + (1 + f * (v0 + q0)) * common_denominator)
    return q0, v0, size, t, max(2 * k0, (2 * t) ** (q0 + 1))


def check_integer_bounds():
    """Exercise the recursion, missing intercept intervals and finite minima."""
    counts = Counter()
    for den in (1, 2, 3):
        eta = Rat(1, den)
        q0, v0, size, t, bound = monomial_step(1, 1, 1, 1, eta, den)
        counts["recursions"] += 1
        require(bound >= 2 * t and size > v0)
        for a in (0, Rat(1, 2), 7):
            # Place exactly one intercept in every interval except the chosen one.
            radii = [(1 + a) * (2 * t) ** i for i in range(q0 + 2)]
            for skip in (0, q0 // 2, q0):
                offsets = [int(radii[i + 1]) for i in range(q0 + 1) if i != skip]
                gaps = [
                    i
                    for i in range(q0 + 1)
                    if not any(radii[i] < h <= radii[i + 1] for h in offsets)
                ]
                require(gaps == [skip])
                start = size * (v0 + q0 * radii[skip])
                copies = 1 + (a + start) * den // 1
                require(start + size * copies <= radii[skip + 1] <= (1 + a) * bound)
                counts["intercept gaps"] += 1
    # Independent chamber decomposition in two variables, arbitrary intercepts.
    # min(two affine functions) has its break at cross along a fixed n_2.
    for k1, k2, a, b, h1, h2, num in product(
        (1, 3), (1, 2), (1, 3, 5), (2, 4), range(4), range(4), (1, 2, 3)
    ):
        gains = {}
        for j in range(8):
            for i in range(14):
                gains[i, j] = num * min(h1 + a * i, h2 + b * j) - 2 * (k1 * i + k2 * j)
        best = max(gains.values())
        vertices = []
        for j in range(8):
            cross = (h2 + b * j - h1) // a
            for i in (0, cross, cross + 1, 13):
                if 0 <= i <= 13:
                    vertices.append(gains[i, j])
        require(best == max(vertices))
        for z in (0, 1, 5):
            rec = min(
                (k1 * i + k2 * j for (i, j), g in gains.items() if g >= z), default=None
            )
            candidates = []
            for j in range(8):
                need = z + 2 * k2 * j - num * h1
                slope = num * a - 2 * k1
                if need > 0 and slope <= 0:
                    continue
                first = ceil(Rat(need, slope)) if need > 0 else 0
                if first <= 13 and gains[first, j] >= z:
                    candidates.append(k1 * first + k2 * j)
            require(rec == min(candidates, default=None))
            counts["integer minima"] += 1
    return counts


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** i * a * determinant([v[:i] + v[i + 1 :] for v in matrix[1:]])
        for i, a in enumerate(matrix[0])
        if a
    )


def check_regular_rays():
    """Track regular blowup charts, discrepancies and binomial face ranks."""
    counts = Counter()
    for dim, depth in ((2, 25), (3, 9), (4, 5)):
        for raw in product(range(1, depth + 1), repeat=dim):
            div = gcd(*raw)
            goal = tuple(x // div for x in raw)
            rays = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
            weights = list(goal)
            discrepancies = [1] * dim
            while sum(x > 0 for x in weights) > 1:
                used = [i for i, x in enumerate(weights) if x > 0]
                idx = min(used, key=weights.__getitem__)
                m = weights[idx]
                old = sum(weights)
                rays[idx] = tuple(sum(rays[i][j] for i in used) for j in range(dim))
                discrepancies[idx] = sum(discrepancies[i] for i in used)
                for i in used:
                    if i != idx:
                        weights[i] -= m
                require(old > sum(weights))
                require(tuple(dot(weights, col) for col in zip(*rays)) == goal)
                counts["stratum steps"] += 1
            idx = weights.index(1)
            require(rays[idx] == goal and discrepancies[idx] == sum(goal))
            require(abs(determinant(rays)) == 1, "unimodular parameter change")
            # The binomial X1^w2 - X2^w1 has equal ray weights.
            # At the identity of the torus compare its two differentials.
            diff = (goal[1], -goal[0]) + (0,) * (dim - 2)
            restricted = [dot(ray, diff) for i, ray in enumerate(rays) if i != idx]
            require(dot(goal, diff) == 0 and any(restricted))
            for p in (2, 3, 5, 7):
                nonsingular = any(v % p for v in diff)
                require(nonsingular == any(v % p for v in restricted))
                counts["Newton rank comparisons"] += 1
                counts["zero differentials"] += not nonsingular
            counts["rays"] += 1
    return counts


def check_taylor_and_gaps():
    """Check concavity on balls and sensitivity to a coefficient gap."""
    counts = Counter()
    for q, s, a, b, c in product((1, 2, 4, 7), (1, 2, 5), range(5), range(6), range(6)):
        # Orders of two Taylor lists on the balls about zero. The second
        # list is allowed to cross the first at any of the chosen depths.
        gain = [
            s * min(a + 3 * j, b + 2 * j, 4 + c)
            + min(b + 5 * j, 2 * a + j, 15 + c)
            - q * j
            for j in range(16)
        ]
        delta = [y - x for x, y in zip(gain, gain[1:])]
        require(delta == sorted(delta, reverse=True))
        for target in (0, 1, 4, 11, 17):
            for strict in (False, True):
                hit = next(
                    (j for j, g in enumerate(gain) if g >= target + int(strict)), None
                )
                if hit is not None:
                    require(hit <= 1 + target, "1/q increment")
                    counts["successful Taylor tests"] += 1
                counts["Taylor targets"] += 1
    for den in range(2, 50):
        # Epsilon=1/den, (x^2) versus (x^2,y^den), numerators over 2*den
        for x, y in product(range(1, 37), range(1, 12)):
            raw = 2 * den * (x + y) - (den + 2) * 2 * x
            truncated = 2 * den * (x + y) - (den + 2) * min(2 * x, den * y)
            require((raw < 0) == (2 * x > den * y))
            require(truncated >= 0)
            counts["congruence comparisons"] += 1
    return counts


def check_ramified_faces():
    """Test the rank failure in R = Z_p[[x,y]]/(p - x^p - y^p)."""
    counts = Counter()
    for p in (2, 3, 5, 7):
        # In R, (x+y)^p / p has constant term one. The other terms
        # come from integral intermediate binomial coefficients after
        # division by p. The equal-weight face is singular at (1,-1).
        require(all(comb(p, i) % p == 0 for i in range(1, p)), p)
        face = 1 + (-1) ** p
        gradient = (p, p * (-1) ** (p - 1))
        require(face % p == 0 and all(d % p == 0 for d in gradient), p)
        counts["singular faces"] += 1
        b = Rat(2, p)
        for m in range(1, 33):
            # Compare the support ideal on the original (x,y)-ray
            # with (p) on the (x,x+y)-ray of the same weights.
            support = 1 + m - b * min(p, m * p)
            actual = 1 + m - b * (m * p)
            require(support == abs(1 - m) and actual == 1 - m, p, m)
            counts["ray pairs"] += 1
            counts["negative witnesses"] += actual < 0
    return counts


def main():
    for check in (
        check_frobenius,
        check_additive,
        check_weak_strict,
        check_surface_paths,
        check_tame,
        check_integer_bounds,
        check_regular_rays,
        check_taylor_and_gaps,
        check_ramified_faces,
    ):
        values = check()
        print(check.__name__, dict(values))
    example = surface_bound([Rat(2, 3), Rat(1, 2)])
    require(example == 16384 and 1 + 2 * example == 32769)
    print("Surface example I={1/2,2/3}: D =", example, "N =", 1 + 2 * example)
    print("PASS. These finite checks do not certify the general proofs.")


if __name__ == "__main__":
    main()
