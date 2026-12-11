#!/usr/bin/env python3
"""Exact certificates for the finite certificates in the accompanying Borsuk paper.

Run with Python 3.10 or later. No dependencies, randomness or solver required.
The paper proves the analytic reductions. This program checks the finite witnesses.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, gcd, isqrt


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


# Root order: the 16 axes, then the 14 four-point affine planes of F_2^3.
# Each coloring is in ascending index order on its current vertex set.
NEGATIVE_COLORING = (
    '340687720432715631817371808800440377032856565626303732320048'
    '554458518828771126215377262206540644838870705155617233735272'
    '880058563603560146417621332836775858460600710041557162217311'
    '561108005656584832420777024271713322417144220888007756565646'
)

ORTHOGONAL_CERTIFICATES = {
    (0,): '050407272163685348843154301778582134673767600452280601162',
    (0, 1): [2,
     '08072527456364',
     [24,
      '28276627488153135770422310055840084016587837444772214356536',
      '0205857873614460232163644187855730324655467711880032667504751881']],
    (0, 1, 2): [7,
     '12071567464364481784522180068',
     [23,
      '70468371055202887543126613004547174683528262387661531354040',
      '270342018565682813154124570788500834645327813066023641757']],
    (0, 1, 2, 3): '05712700656353501867136057878242013862563414844132768',
    (0, 1, 2, 4): [6,
     '086321271733645818065524330784613324',
     '7250076323812771463857378625358461046450381247360846188153'],
    (0, 1, 2, 3, 4): '57243514786384201812026463038086018147550748505682',
    (0, 1, 2, 3, 4, 5): '0851232746611457684422730017864651746',
    (0, 1, 2, 3, 4, 5, 6): '6103752745533468188452215307',
    (0, 1, 2, 3, 4, 5, 6, 7): '6805213745636454188452',
}

def frame_roots():
    roots = []
    for i in range(8):
        for sign in (-2, 2):
            v = [0] * 8
            v[i] = sign
            roots.append(tuple(v))
    blocks = [tuple(i for i in range(8) if (i & a).bit_count() % 2 == b)
              for a in range(1, 8) for b in (0, 1)]
    for block in blocks:
        for signs in product((-1, 1), repeat=4):
            v = [0] * 8
            for i, sign in zip(block, signs):
                v[i] = sign
            roots.append(tuple(v))
    return roots, blocks


def doubled_e8_roots():
    # Twice the usual norm-squared-two E8 roots, in integer coordinates.
    doubled = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            doubled.append(tuple(v))
    doubled.extend(v for v in product((-1, 1), repeat=8) if v.count(-1) % 2 == 0)
    return doubled


def conventional_root_images():
    images = set()
    for v in doubled_e8_roots():
        w = []
        for a, b in zip(v[::2], v[1::2]):
            require((a + b) % 2 == (a - b) % 2 == 0, 'nonintegral frame image')
            w.extend(((a + b) // 2, (a - b) // 2))
        images.add(tuple(w))
    return images


def affine_permutations():
    # The images of 1, 2, 4 determine a linear map on F_2^3.
    maps = []
    for a, b, c in permutations(range(1, 8), 3):
        if c == a ^ b:
            continue
        linear = (0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c)
        for shift in range(8):
            maps.append(tuple(t ^ shift for t in linear))
    require(len(set(maps)) == 1344, 'affine group count')
    return maps


def check_root_symmetries(roots, blocks, maps):
    root_set = set(roots)
    require(len(root_set) == 240 and root_set == conventional_root_images(),
            'frame coordinates differ from the E8 first shell')
    require(all(dot(r, r) == 4 for r in roots), 'root norm')
    for a in roots:
        for x in roots:
            inner = dot(x, a)
            require(inner % 2 == 0, 'nonintegral reflection coefficient')
            image = tuple(xi - (inner // 2) * ai for xi, ai in zip(x, a))
            require(image in root_set, 'reflection fails to preserve roots')

    # For a nonaxis root orthogonal to already chosen coordinate axes,
    # this reflection fixes those axes and makes the new root a coordinate axis.
    for r in roots:
        support = [i for i, v in enumerate(r) if v]
        if len(support) == 1:
            continue
        for j in support:
            a = tuple(-v if i == j else v for i, v in enumerate(r))
            target = tuple(2 * v if i == j else 0 for i, v in enumerate(r))
            require(a in root_set and dot(a, r) == 2, 'invalid axis pivot')
            require(tuple(x - y for x, y in zip(r, a)) == target, 'axis pivot image')

    planes = {frozenset(b) for b in blocks}
    for p in maps:
        require(set(p) == set(range(8)), 'map is not a permutation')
        require({frozenset(p[i] for i in b) for b in planes} == planes,
                'affine map fails to preserve the planes')
    covered = set()
    for anchors in ORTHOGONAL_CERTIFICATES:
        orbit = {frozenset(p[i] for i in anchors) for p in maps}
        require(covered.isdisjoint(orbit), 'duplicate anchor type')
        covered.update(orbit)
    require(len(covered) == 255, 'missing nonempty axis set')


def pool_symmetries(points, anchors, maps):
    positions = {point: i for i, point in enumerate(points)}
    group = []
    anchor_set = set(anchors)
    sign_choices = [(1,) if i in anchor_set else (1, -1) for i in range(8)]
    for p in maps:
        if {p[i] for i in anchors} != anchor_set:
            continue
        for signs in product(*sign_choices):
            perm = tuple(positions[tuple(sign * r[j] for j, sign in zip(p, signs))]
                         for r in points)
            require(len(set(perm)) == len(points), 'invalid pool symmetry')
            group.append(perm)
    return group


def verify_tree(node, vertices, margin, group, counts):
    order = sorted(vertices)
    if isinstance(node, str):
        require(len(node) == len(order) and set(node) <= set('012345678'),
                'invalid leaf coloring')
        for i, j in combinations(range(len(order)), 2):
            if margin[order[i]][order[j]] == 0:
                require(node[i] != node[j], 'monochromatic diameter pair')
        counts['leaves'] += 1
        return
    u, missing_orbit, contains_representative = node
    require(group and u in vertices, 'invalid branch')
    orbit = {p[u] for p in group}
    require(all({p[v] for v in vertices} == vertices for p in group),
            'symmetry changes the current pool')
    counts['branches'] += 1
    verify_tree(missing_orbit, vertices - orbit, margin, group, counts)
    # A compatible selection meeting the orbit can be moved to contain u.
    reduced = {v for v in vertices if margin[u][v] >= 0}
    stabilizer = [p for p in group if p[u] == u]
    verify_tree(contains_representative, reduced, margin, stabilizer, counts)


def verify_e8():
    roots, blocks = frame_roots()
    maps = affine_permutations()
    check_root_symmetries(roots, blocks, maps)
    counts = Counter()
    require(len(NEGATIVE_COLORING) == 240 and set(NEGATIVE_COLORING) <= set('012345678'),
            'invalid whole-shell coloring')
    for i, j in combinations(range(len(roots)), 2):
        value = dot(roots[i], roots[j])
        counts[value] += 1
        if value < 0:
            require(NEGATIVE_COLORING[i] != NEGATIVE_COLORING[j],
                    'monochromatic negative inner product')
    require(counts == {-4: 120, -2: 6720, 0: 15120, 2: 6720}, 'E8 pair histogram')
    stats = Counter()
    for anchors, certificate in ORTHOGONAL_CERTIFICATES.items():
        points = [r for r in roots if min(r[i] for i in anchors) >= 0
                  and max(r[i] for i in anchors) > 0]
        gram = [[dot(x, y) for y in points] for x in points]
        group = None if isinstance(certificate, str) else pool_symmetries(points, anchors, maps)
        verify_tree(certificate, set(range(len(points))), gram, group, stats)
    require(stats == {'leaves': 14, 'branches': 5}, 'unexpected certificate tree sizes')
    print('E8: 240 roots, 28680 pairs, 255 axis sets, 5 orbit splits, 14 verified leaf colorings.')


def verify_cube():
    roots = set(frame_roots()[0])
    images = []
    for word in range(256):
        # Twice the centered point. The odd-parity class receives one reflection.
        signs = [1 if word & (1 << i) else -1 for i in range(8)]
        if word.bit_count() % 2:
            signs[0] = -signs[0]
        frame = []
        for a, b in zip(signs[::2], signs[1::2]):
            frame.extend(((a + b) // 2, (a - b) // 2))
        require(tuple(frame) in roots, 'cube parity class missed the root shell')
        images.append(frame)
    for x, y in combinations(range(256), 2):
        hamming = (x ^ y).bit_count()
        opposite_parity = (x.bit_count() - y.bit_count()) % 2
        require(hamming % 2 == opposite_parity, 'Hamming distance parity')
        if not opposite_parity:
            square = sum((a - b)**2 for a, b in zip(images[x], images[y]))
            require(square == 2 * hamming, 'cube parity class distance changed')
    print('Binary cube: both parity embeddings and all 32640 vertex pairs verified.')


def binary_four_dimensional_codes():
    for pivot in combinations(range(8), 4):
        free = [(i, j) for i, p in enumerate(pivot) for j in range(p + 1, 8) if j not in pivot]
        for bits in range(1 << len(free)):
            rows = [1 << p for p in pivot]
            for place, (i, j) in enumerate(free):
                if (bits >> place) & 1:
                    rows[i] |= 1 << j
            code = [0]
            for row in rows:
                code += [v ^ row for v in code]
            yield code


def ternary_codes():
    for dimension in range(5):
        for pivot in combinations(range(4), dimension):
            free = [(i, j) for i, p in enumerate(pivot) for j in range(p + 1, 4)
                    if j not in pivot]
            for entries in product(range(3), repeat=len(free)):
                rows = [[int(j == p) for j in range(4)] for p in pivot]
                for (i, j), entry in zip(free, entries):
                    rows[i][j] = entry
                code = [(0, 0, 0, 0)]
                for r in rows:
                    code = [tuple((v[j] + t * r[j]) % 3 for j in range(4))
                            for v in code for t in range(3)]
                yield code


def verify_codes():
    total = exceptional = 0
    for code in binary_four_dimensional_codes():
        total += 1
        if min(x.bit_count() for x in code[1:]) >= 4:
            require(255 in code, 'binary code missing the all-ones word')
            exceptional += 1
    require((total, exceptional) == (200787, 30), 'binary RREF totals')
    ternary = 0
    for code in ternary_codes():
        ternary += 1
        if len(code) > 9:
            require(any(0 < sum(x != 0 for x in v) <= 2 for v in code),
                    'ternary code has no short word')
    require(ternary == 212, 'ternary RREF total')
    print('Codes: 200787 binary four-dimensional subspaces, 30 exceptional; 212 ternary subspaces.')


def matrix_rank(matrix):
    rows = [[Q(e) for e in row] for row in matrix]
    r = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        scale = rows[r][col]
        rows[r] = [v / scale for v in rows[r]]
        for i in range(r + 1, len(rows)):
            factor = rows[i][col]
            rows[i] = [a - factor * b for a, b in zip(rows[i], rows[r])]
        r += 1
    return r


def eisenstein_inner_norm(x, y):
    # Each pair (a,b) represents a + b*w, where w^2 = -1-w.
    real = omega = 0
    for (a, b), (c, d) in zip(x, y):
        a, b = a - b, -b  # conjugate
        real += a * c - b * d
        omega += a * d + b * c - b * d
    return real * real - real * omega + omega * omega


def verify_qutrit():
    vectors = []
    for i in range(3):
        for a, b in ((1, 0), (0, 1), (-1, -1)):
            v = [(0, 0)] * 3
            v[i], v[(i + 1) % 3] = (1, 0), (-a, -b)
            vectors.append(v)
    gram = []
    for i, x in enumerate(vectors):
        require(eisenstein_inner_norm(x, x) == 4, 'Hesse vector norm')
        row = []
        for j, y in enumerate(vectors):
            tr_product = Q(eisenstein_inner_norm(x, y), 4)
            require(tr_product == (1 if i == j else Q(1, 4)), 'Hesse overlap')
            row.append(tr_product - Q(1, 3))
        gram.append(row)
    require(matrix_rank(gram) == 8 and all(sum(r) == 0 for r in gram), 'Hesse rank/center')
    require(all(gram[i][i] + gram[j][j] - 2 * gram[i][j] == Q(3, 2)
                for i, j in combinations(range(9), 2)), 'Hesse simplex distances')

    # The phase proof uses degrees and rational bounds. If all three residuals
    # have modulus >= 45 degrees, no possible sum is a multiple of 120.
    for signs in product((-1, 1), repeat=3):
        intervals = [(-60, -45) if s < 0 else (45, 60) for s in signs]
        lo, hi = map(sum, zip(*intervals))
        require(all(not lo <= multiple <= hi for multiple in (-120, 0, 120)),
                'phase interval contains a possible cyclic sum')
    a, b = 21, 20
    alpha, beta = Q(a*a - b*b, a*a + b*b), Q(2*a*b, a*a + b*b)
    require(0 < alpha < Q(1, 20) and beta > Q(99, 100), 'tilted cap coefficients')
    require(beta / (1 + alpha) == Q(b, a) > Q(19, 20), 'cap switch point')
    require(-Q(1, 20) + Q(99, 100)*Q(19, 20) - Q(9, 10)**2 > 0, 'unequal amplitudes')
    require(2*Q(7, 10)**2 < 1, 'cos(pi/4) lower bound')
    require(-Q(1, 20) + 2*Q(99, 100)*Q(9, 10)**2*Q(7, 10) - 1 > 0, 'comparable amplitudes')
    bounds = [alpha*Q(24,25)-Q(1,25), (beta-(1+alpha)*Q(9,10))/10,
              -Q(1,20)+Q(99,100)*Q(9,10)-Q(81,100),
              -Q(1,20)+2*Q(99,100)*Q(81,100)*Q(7,10)-1]
    require(min(bounds) > Q(1,200) and Q(1,2)+Q(1,1200)==Q(601,1200),
            'explicit cap overlap margin')
    print('Projectors: all 36 Hesse simplex distances 3/2 squared, rank 8; nine-cap inequalities pass.')


def verify_clifford_torus():
    # Use monomials z^i w^j for the two angles. Expanding 4*cos(g)*cos(d)
    # gives the same terms as 2*cos(g+d) + 2*cos(g-d).
    product_terms = Counter((i, j) for i in (-1, 1) for j in (-1, 1))
    sum_terms = Counter((s, s * t) for t in (-1, 1) for s in (-1, 1))
    require(product_terms == sum_terms, 'cosine product identity')
    require(2 * (1 - (Q(1, 2)**2)**2) == Q(15, 8) < 2, 'Clifford rectangle diameter bound')
    print('Clifford torus: cosine identity and nine-rectangle squared diameter bound 15/8 verified.')


def verify_bipartite_threshold():
    gram = [[(Q(int(i == j), 2) - Q(1, 10) if i // 5 == j // 5 else Q(0))
             for j in range(10)] for i in range(10)]
    require(matrix_rank(gram) == 8, 'orthogonal simplex rank')
    require(all(sum(row[:5]) == sum(row[5:]) == 0 for row in gram), 'simplex centroids')
    for i, j in combinations(range(10), 2):
        sq = gram[i][i] + gram[j][j] - 2*gram[i][j]
        require(sq == (1 if i // 5 == j // 5 else Q(4, 5)), 'simplex distance')
    bounds = [1 - (Q(1, p) + Q(1, q))/2 for p in range(1, 10) for q in range(1, 11-p)]
    require(max(bounds) == Q(4, 5), 'convex support bound')
    print('Topology: sharp squared threshold 4/5; two orthogonal 4-simplices, rank 8, all 45 pairs.')


def q5_sign(a, b):
    """Sign of a + b*sqrt(5), with rational coefficients."""
    sign = lambda x: int(x > 0) - int(x < 0)
    if not a or not b or sign(a) == sign(b):
        return sign(a) or sign(b)
    return sign(a) * sign(a*a - 5*b*b)


def positive_q5_rank(matrix):
    """Check positive semidefiniteness and rank in the real field Q(sqrt(5))."""
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c + 5*b*d, a*d + b*c
    rank = 0
    while matrix:
        signs = [q5_sign(*row[i]) for i, row in enumerate(matrix)]
        require(min(signs) >= 0, 'negative diagonal in a Schur complement')
        if not any(signs):
            require(all(v == (0, 0) for row in matrix for v in row), 'indefinite residual')
            break
        p = signs.index(1)
        rest = [i for i in range(len(matrix)) if i != p]
        # This is the Schur complement times its positive pivot. Remove common
        # integer factors after each step to limit the size of intermediate values.
        next_rows = []
        factor = 0
        for i in rest:
            row = []
            for j in rest:
                lhs = mul(matrix[p][p], matrix[i][j])
                rhs = mul(matrix[i][p], matrix[p][j])
                a, b = lhs[0]-rhs[0], lhs[1]-rhs[1]
                row.append((a, b))
                factor = gcd(factor, gcd(a, b))
            next_rows.append(row)
        factor = factor or 1
        matrix = [[(a//factor, b//factor) for a, b in row] for row in next_rows]
        rank += 1
    return rank


def verify_pentagon_extension():
    # Three groups of five points. Store twice each squared distance as a+b*sqrt(5).
    def twice_distance(i, j):
        if i == j:
            return 0, 0
        if i // 5 == j // 5 and (i - j) % 5 in (1, 4):
            return 3, -1
        return 2, 0

    vertices = range(15)
    old = [[twice_distance(i, j) for j in vertices] for i in vertices]
    # 60 times the centered Gram matrix, with T=1/2-sqrt(5)/30 on its diagonal before scaling.
    gram = [[(30-15*a, -2-15*b) for a, b in row] for row in old]
    require(all(sum(a for a, _ in row) == sum(b for _, b in row) == 0 for row in gram),
            'pentagon centroid')
    require(positive_q5_rank(gram) == 8, 'pentagon Euclidean rank')
    edges = [e for e in combinations(vertices, 2) if old[e[0]][e[1]] == (2, 0)]
    require(len(edges) == 90, 'pentagon contact graph')
    # Every color class lies in one group. Check the local bounds, including
    # a color certificate, on all five vertices and all their subsets.
    for group in range(3):
        block = list(range(5*group, 5*group+5))
        colors = (0, 0, 1, 1, 2)
        require(all(colors[i] != colors[j] for i, j in combinations(range(5), 2)
                    if old[block[i]][block[j]] == (2, 0)), 'pentagon 3-coloring')
        require(all(any(old[a][b] == (2, 0) for a, b in combinations(t, 2))
                    and any(old[a][b] != (2, 0) for a, b in combinations(t, 2))
                    for t in combinations(block, 3)), 'pentagon clique or independent triple')
    require(all(old[i][j] == (2, 0) for i, j in combinations(vertices, 2) if i//5 != j//5),
            'missing complete join')

    # In units of 30 the scale equation is
    # f(z) = (30-4*sqrt(5))*z^2 + 4*sqrt(5)*z - (15+sqrt(5)).
    def polynomial_sign(z):
        return q5_sign(30*z*z-15, -4*z*z+4*z-1)
    lo, hi = Q(5, 7), Q(18, 25)
    require(polynomial_sign(lo) < 0 < polynomial_sign(hi), 'scale interval')
    require(lo*lo > Q(1, 2) and hi*hi*Q(3, 2) < 1, 'gap between distance levels')
    # 2/5 < T < 7/16 implies every added point has norm squared below T.
    require(q5_sign(15-30*Q(2, 5), -1) > 0 and q5_sign(15-30*Q(7, 16), -1) < 0
            and hi*hi*(4*Q(7, 16)-1) < Q(2, 5), 'old and new points coincide')
    palette = [3*(v//5) + (0, 0, 1, 1, 2)[v%5] for v in vertices]
    contacts = Counter()
    for p, q in edges:
        common = [v for v in vertices if old[v][p] == old[v][q] == (2, 0)]
        contacts[len(common)] += 1
        require(len({palette[v] for v in common}) < 9, 'no old color left at an added point')
    require(contacts == {9: 75, 10: 15}, 'added-point contacts')
    # Colors for the diameter graph after the diameter increases to sqrt(2)*z.
    colors = ('113332233333444342444444144424444441112211111131221111122'
              '555552255505200000222022222200000')
    require(len(colors) == len(edges) and set(colors) == set('012345'), 'six-color palette')
    by_length = Counter()
    for i, j in combinations(range(len(edges)), 2):
        four = [old[p][q] for p in edges[i] for q in edges[j]]
        # Twice the squared distance between the endpoint sums, before scaling by z.
        a = sum(x for x, _ in four) - 4
        b = sum(y for _, y in four)
        require(q5_sign(a, b) > 0, 'coincident added points')
        by_length[a, b] += 1
        if all(v == (2, 0) for v in four):
            require((a, b) == (4, 0) and colors[i] != colors[j], 'six-color conflict')
        else:
            require(q5_sign(a-5, b+1) <= 0, 'distance above the next allowable level')
    require(by_length == {(4, 0): 1350, (5, -1): 1350, (2, 0): 825,
                          (6, -2): 300, (3, -1): 165, (7, -3): 15}, 'distance histogram')
    # For unequal edge coefficients the squared cross-distance equals its
    # value with all four old distances set to one, less the weighted deficits.
    # Check the polynomial for the all-one case on a full interpolation grid.
    # It has degree at most 1 in T and at most 2 in each of u and v.
    for t, u, v in product((Q(2, 5), Q(3, 7)), (0, Q(1, 4), Q(1, 3)), (0, Q(1, 5), Q(2, 7))):
        norm1 = t*(1+u)**2-u-t*u*u
        norm2 = t*(1+v)**2-v-t*v*v
        distance = norm1 + norm2 - (2*t-1)*(1+u)*(1+v)
        require(distance == 1+(1-2*t)*u*v, 'unequal edge coefficient identity')
    # For this seed, 2*T - s = -1/2 + (13/30)*sqrt(5).
    require(q5_sign(-Q(1, 2), Q(13, 30)) > 0, 'seed misses the uniform edge-curve criterion')
    # On a convex cyclic order a=0, b1=2, b=4, b2=6, one extra endpoint
    # may coincide with an outer neighbor or lie in any of the four gaps.
    def meet(edge, other):
        i, j = sorted(edge)
        k, l = other
        return bool(set(edge) & set(other)) or (i < k < j) != (i < l < j)
    require(all(not (meet((4, c), (0, 2)) and meet((4, c), (0, 6)))
                for c in (1, 2, 3, 5, 6, 7)), 'convex crossing degree lemma')
    # r^2 + 3h^2/4 = (10+sqrt(5))/20, with r^2=(5-sqrt(5))/10 and h^2=sqrt(5)/5.
    require(-Q(1, 10)+Q(3, 4)*Q(1, 5) == Q(1, 20) > 0, 'diameter on the common sphere')
    print('Pentagon join: rank-eight construction, 15 vertices, clique 6, chromatic number 9;')
    print('  90 extensions, 4005 new-new pairs, 1350 largest pairs, six-color certificate.')


def span_diagram_types(basis):
    """Types of the connected induced simple-root diagrams in one E8 subsystem."""
    types = set()
    for n in range(1, 9):
        for subset in combinations(range(8), n):
            adjacent = {i: {j for j in subset if dot(basis[i], basis[j]) == -4} for i in subset}
            seen = {subset[0]}
            pending = list(seen)
            while pending:
                nxt = adjacent[pending.pop()] - seen
                seen.update(nxt)
                pending.extend(nxt)
            if len(seen) != n:
                continue
            forks = [i for i in subset if len(adjacent[i]) > 2]
            if not forks:
                types.add(('path', n))
                continue
            require(len(forks) == 1 and len(adjacent[forks[0]]) == 3, 'unexpected fork')
            arms = []
            for neighbor in adjacent[forks[0]]:
                prev, v, length = forks[0], neighbor, 1
                while adjacent[v] - {prev}:
                    (w,) = adjacent[v] - {prev}
                    prev, v, length = v, w, length+1
                arms.append(length)
            types.add(('fork', *sorted(arms)))
    return types


def verify_ring31_extension():
    """Check the finite diameter incidences for the unequal-coefficient 31-gon construction."""
    n = 31
    upper_sine_sq = Q(4, n*n)
    upper_radius_sq = 1 / (4*(1-upper_sine_sq))
    require(upper_radius_sq < Q(1, 3) and (1+upper_radius_sq)/3 < Q(4, 9), '31-gon radii')
    require(8*upper_sine_sq < Q(1, 25) == (1-2*Q(4, 9))/(1+Q(2, 3))**2, '31-gon gap')
    require(Q(5, n) < Q(1, 6), 'five-step chord angle')
    old = [(g, i) for g in range(3) for i in range(n)]
    ends = [((0, (14*i) % n), (1, (15*i) % n)) for i in range(n)]
    def step(i, j):
        return min((i-j) % n, (j-i) % n)
    def far(p, q):
        return p[0] != q[0] or step(p[1], q[1]) == 15
    def color(p):
        group, i = p
        j = (-2*i) % n  # the inverse of the 15-step around this odd cycle
        return 3*group + (2 if j == n-1 else j % 2)
    counts = Counter()
    checked = 0
    for p, q in combinations(old, 2):
        checked += 1
        if far(p, q):
            require(color(p) != color(q), 'old 31-gon color conflict')
            counts['old'] += 1
    for a, b in ends:
        for p in old:
            checked += 1
            if far(a, p) and far(b, p):
                require(color(b) != color(p), 'mixed 31-gon color conflict')
                counts['mixed'] += 1
    for (i, (a, b)), (j, (c, d)) in combinations(enumerate(ends), 2):
        checked += 1
        da, db = step(a[1], c[1]), step(b[1], d[1])
        if da == 14:
            require(db == 15 and step(i, j) == 1 and color(b) != color(d), 'new unit contact')
            counts['new'] += 1
        elif da == 15:
            require(db == 5 and step(i, j) == 10, 'uncontrolled long chord')
        else:
            require(da <= 13 and step(i, j) != 1, 'uncontrolled 31-gon pair')
    require(checked == 7626 and counts == {'old': 2976, 'mixed': 1085, 'new': 31}, '31-gon totals')
    print('Unequal edge coefficients: 124 points, 7626 pairs, 31 new unit contacts, exactly nine colors.')


def verify_root_diagram_embeddings():
    # Coordinates are twice the usual E8 roots in this check.
    def pair(i, a, j, b):
        v = [0] * 8
        v[i], v[j] = a, b
        return tuple(v)
    chain = [pair(i, -2, i+1, 2) for i in range(7)]
    d8 = chain + [pair(6, -2, 7, -2)]
    e8 = [(1, -1, -1, -1, -1, -1, -1, 1), pair(0, 2, 1, 2), *chain[:6]]
    a8 = [pair(0, -2, 1, -2), pair(0, 2, 2, -2), pair(0, -2, 1, 2),
          (1, -1, 1, -1, -1, -1, -1, -1), pair(3, 2, 4, 2),
          pair(3, -2, 5, 2), pair(5, -2, 6, 2), pair(6, -2, 7, 2)]
    types = set()
    for basis in (a8, d8, e8):
        require(all(dot(v, v) == 8 and sum(v) % 4 == 0 and len({x % 2 for x in v}) == 1
                    for v in basis), 'simple root outside doubled E8')
        require(all(dot(v, w) in (0, -4) for v, w in combinations(basis, 2)),
                'simple-root inner products')
        require(matrix_rank(basis) == 8, 'simple-root basis rank')
        types |= span_diagram_types(basis)
    expected = {('path', n) for n in range(1, 9)}
    expected.update(('fork', p, q, r) for p in range(1, 7) for q in range(p, 7)
                    for r in range(q, 7) if 1+p+q+r <= 8
                    and Q(1, p+1) + Q(1, q+1) + Q(1, r+1) > 1)
    require(types == expected, 'positive-definite diagram missing from the root shell')


def srg_parameter_rows():
    rows = []
    for n in range(10, 45):
        for k in range(9, n-1):
            for lam in range(k-1):
                mu, rem = divmod(k*(k-1-lam), n-k-1)
                if rem or not 0 < mu < k:
                    continue
                a = lam - mu
                delta = a*a + 4*(k-mu)
                root = isqrt(delta)
                if root*root != delta:
                    # The two conjugate restricted eigenvalues must have equal multiplicity.
                    if (n-1) % 2 == 0 and (n-1)//2 <= 8 and 2*k+(n-1)*a == 0:
                        rows.append((n, k, lam, mu, None, (n-1)//2))
                    continue
                mult, rem = divmod(2*k+(n-1)*(a+root), 2*root)
                if not rem and 1 <= mult <= 8:
                    rows.append((n, k, lam, mu, Q(a+root, 2), mult))
    return rows


def cubic_graphs_on_eight():
    """Generate each labeled simple cubic graph once, fixing vertices in order."""
    links = [0] * 8
    def complete(v):
        if v == 8:
            yield tuple(links)
            return
        candidates = [w for w in range(v+1, 8) if links[w].bit_count() < 3]
        for neighbors in combinations(candidates, 3-links[v].bit_count()):
            for w in neighbors:
                links[v] ^= 1 << w
                links[w] ^= 1 << v
            yield from complete(v+1)
            for w in neighbors:
                links[v] ^= 1 << w
                links[w] ^= 1 << v
    yield from complete(0)


def verify_srg():
    expected = [(16, 9, 4, 6, 1, 6), (21, 10, 3, 6, 1, 6), (25, 16, 9, 12, 1, 8),
                (27, 10, 1, 5, 1, 6), (28, 9, 0, 4, 1, 6), (28, 15, 6, 10, 1, 7),
                (36, 21, 10, 15, 1, 8)]
    require(srg_parameter_rows() == expected, 'strongly regular parameter list')
    verify_root_diagram_embeddings()
    total = good = 0
    for graph in cubic_graphs_on_eight():
        total += 1
        if any(not ((graph[i] >> j) & 1) and (graph[i] & graph[j]).bit_count() > 1
               for i, j in combinations(range(8), 2)):
            continue
        good += 1
        group = graph[0] | 1
        require(all(graph[i] | (1 << i) == (group if (group >> i) & 1 else 255 ^ group)
                    for i in range(8)), '25-vertex neighborhood differs from two 4-cliques')
    require((total, good) == (19355, 35), 'labeled cubic neighborhood counts')
    require(3*7-3*(4-1) > 14-3, '36-vertex claw inequality')
    for length in (5, 7, 9, 11, 13):
        for mask in range(1 << length):
            positions = [i for i in range(length) if mask & (1 << i)]
            if len(positions) <= 2:
                continue
            gaps = [(j - i) % length for i, j in zip(positions, positions[1:]+positions[:1])]
            require(any(g % 2 and g + 2 < length for g in gaps), 'shorter odd cycle missing')
        require(6*length > 2*14, 'odd cycle fits in the local complement')
    for n, labels, colors, params in (
        (25, [(i, j) for i in range(5) for j in range(5, 10)], lambda e: e[0], (16, 9, 12)),
        (36, list(combinations(range(9), 2)), lambda e: min(e[0], 6), (21, 10, 15))
    ):
        neighbors = [{j for j, b in enumerate(labels) if set(a).isdisjoint(b)} for a in labels]
        k, lam, mu = params
        require(len(labels) == n and all(len(s) == k for s in neighbors), 'line graph size/degree')
        for i, j in combinations(range(n), 2):
            edge = j in neighbors[i]
            require(len(neighbors[i] & neighbors[j]) == (lam if edge else mu), 'line graph parameters')
            require(not edge or colors(labels[i]) != colors(labels[j]), 'line graph coloring')
    print('Strongly regular diameter graphs of two-distance sets: all 7 parameter rows excluded;')
    print('  positive root diagrams through rank 8, 19355 cubic neighborhoods, and both line graphs checked.')


# Canonical unlabeled near-distance graphs of affine bases, using ordered refinement.
def near_rows(code, size):
    rows = [0] * size
    for j in range(1, size):
        block = (code >> (j * (j - 1) // 2)) & ((1 << j) - 1)
        rows[j] |= block
        for i in range(j):
            if block & (1 << i):
                rows[i] |= 1 << j
    return rows


def two_gram(rows):
    n = len(rows)
    distances = [[0 if i == j else 4 - 2 * ((rows[i] >> j) & 1)
                  for j in range(n)] for i in range(n)]
    gram = [[(distances[0][i] + distances[0][j] - distances[i][j]) // 2
             for j in range(1, n)] for i in range(1, n)]
    return distances[0], gram


def canonical_near_graph(rows):
    n = len(rows)
    twins = [[not ((rows[i] ^ rows[j]) & ~((1 << i) | (1 << j)))
              for j in range(n)] for i in range(n)]

    def refine(cells):
        while True:
            masks = [sum(1 << v for v in cell) for cell in cells]
            refined = []
            for cell in cells:
                groups = {}
                for v in cell:
                    sig = tuple((rows[v] & mask).bit_count() for mask in masks)
                    groups.setdefault(sig, []).append(v)
                refined.extend(groups[key] for key in sorted(groups))
            if len(refined) == len(cells):
                break
            cells = refined
        for index, cell in enumerate(cells):
            if all(twins[cell[0]][v] for v in cell):
                continue
            representatives = []
            codes = []
            for v in cell:
                if any(twins[v][w] for w in representatives):
                    continue
                representatives.append(v)
                split = [[v], [w for w in cell if w != v]]
                codes.append(refine(cells[:index] + split + cells[index + 1:]))
            return min(codes)
        order = [v for cell in cells for v in cell]
        return sum(((rows[order[j]] >> order[i]) & 1) << (j * (j - 1) // 2 + i)
                   for j in range(1, n) for i in range(j))

    return refine([list(range(n))])


def integral_adjugate(gram):
    """Return the positive determinant and adjugate, or None on a nonpositive pivot."""
    n = len(gram)
    work = [row + [int(i == j) for j in range(n)] for i, row in enumerate(gram)]
    divisor = 1
    for k in range(n):
        pivot_row = work[k]
        pivot = pivot_row[k]
        if pivot <= 0:
            return None
        for i, row in enumerate(work):
            if i != k:
                factor = row[k]
                numerators = [pivot*x - factor*y for x, y in zip(row, pivot_row, strict=True)]
                require(all(z % divisor == 0 for z in numerators), 'inexact fraction-free division')
                work[i] = [z // divisor for z in numerators]
        divisor = pivot
    adj = [row[n:] for row in work]
    require(all(dot(row, column) == divisor * (i == j)
                for j, column in enumerate(zip(*adj)) for i, row in enumerate(gram)),
            'scaled inverse identity')
    return divisor, adj


def two_distance_bases():
    # Checking a one-point extension needs only the parent's inverse and one Schur complement.
    parents = [0]
    for n in range(2, 10):
        base_size = n - 1
        found = set()
        for code in parents:
            old = near_rows(code, base_size)
            degrees = [row.bit_count() for row in old]
            d0, gram = two_gram(old)
            det, adj = integral_adjugate(gram)
            for mask in range(1 << base_size):
                degree = mask.bit_count()
                if any(old_degree + ((mask >> i) & 1) < degree
                       for i, old_degree in enumerate(degrees)):
                    continue
                near_origin = mask & 1
                w = [d0[i]//2 - near_origin + ((mask >> i) & 1) for i in range(1, base_size)]
                if sum(v * dot(row, w) for row, v in zip(adj, w)) >= (4-2*near_origin)*det:
                    continue
                rows = [v | (((mask >> i) & 1) << base_size) for i, v in enumerate(old)] + [mask]
                found.add(canonical_near_graph(rows))
        parents = sorted(found)
        yield n, parents


def all_clique_numbers(graph):
    table = [0] * (1 << len(graph))
    for mask in range(1, len(table)):
        bit = mask & -mask
        rest = mask ^ bit
        table[mask] = max(table[rest], 1 + table[rest & graph[bit.bit_length()-1]])
    return table


def two_distance_pool(code, n, signatures=None):
    near = near_rows(code, n)
    full = (1 << n) - 1
    far = [full ^ (row | (1 << i)) for i, row in enumerate(near)]
    cliques = all_clique_numbers(far)
    k = cliques[full]
    if k <= 2:
        return None  # handled by the triangle-free bound
    degrees = [row.bit_count() for row in far]
    d0, gram = two_gram(near)
    d = n - 1
    det, adj = integral_adjugate(gram)
    # Records are (squared norm, inner products with basis vectors, scaled coordinates).
    points = [(0, [0] * d, [0] * d)]
    for i in range(d):
        points.append((d0[i+1], gram[i], [det * (i == j) for j in range(d)]))

    # For w=b+1_mask, update its quadratic form a coordinate at a time.
    cross_terms = []
    for i, row in enumerate(adj):
        sums = [0]
        for entry in row[:i]:
            sums += [v + 2*entry for v in sums]
        cross_terms.append(sums)
    for near_origin in (0, 1):
        sq = 4 - 2*near_origin
        b = [v//2 - near_origin for v in d0[1:]]
        adj_b = [dot(row, b) for row in adj]
        norms = [dot(b, adj_b)]
        for i, cross in enumerate(cross_terms):
            increment = 2*adj_b[i] + adj[i][i]
            norms += [v + increment + z for v, z in zip(norms, cross)]
        for mask, value in enumerate(norms):
            if value != sq*det:
                continue
            far_mask = full ^ ((mask << 1) | near_origin)
            if cliques[far_mask] == k:
                continue
            w = [v + ((mask >> j) & 1) for j, v in enumerate(b)]
            coords = [dot(row, w) for row in adj]
            require(dot(coords, w) == value, 'candidate squared norm')
            barycentric = [det - sum(coords)] + coords
            for i, coefficient in enumerate(barycentric):
                rest = full ^ (1 << i)
                neighbors = rest & far_mask
                if (coefficient and neighbors.bit_count() > degrees[i]
                        and max(cliques[rest], 1 + cliques[neighbors]) == k):
                    break
            else:
                points.append((sq, w, coords))
                if signatures is not None:
                    signatures.append("".join(str(t) for t in
                        [sq] + [sq + d0[j+1] - 2*dot_j for j, dot_j in enumerate(w)]))
    graph = [0] * len(points)
    for i, (sq, _, coords) in enumerate(points):
        for j in range(i):
            other_sq, other_w, _ = points[j]
            if (sq + other_sq)*det - 2*dot(coords, other_w) == 4*det:
                graph[i] |= 1 << j
                graph[j] |= 1 << i
    return graph


def greedy_pool_coloring(graph):
    left = list(range(len(graph)))
    seen = [0] * len(graph)
    coloring = [0] * len(graph)
    degrees = [row.bit_count() for row in graph]
    while left:
        v = max(left, key=lambda i: (seen[i].bit_count(), degrees[i], -i))
        bit = (seen[v] + 1) & ~seen[v]
        if bit > (1 << 8):
            return None
        coloring[v] = bit.bit_length() - 1
        left.remove(v)
        for w in left:
            if graph[v] & (1 << w):
                seen[w] |= bit
    return coloring


TWO_DISTANCE_COLORS = {
    35992002560: '2154737103534547583571161517603430808540086668876',
    37624766464: '45267773610585277800058716665826311382302383001844004664313',
    52756236800: '4736810302651578611333736361852275225187580520010',
    52765395712: '2105568703556611638853177336701408468040733484174',
}


def verify_two_distances(export=None):
    expected = (2, 4, 10, 28, 94, 366, 1566, 6140)
    stats = Counter()
    exceptions = set()
    maximum = 0
    for n, codes in two_distance_bases():
        require(len(codes) == expected[n-2], 'affine basis census at size ' + str(n))
        for code in codes:
            signatures = [] if export is not None else None
            graph = two_distance_pool(code, n, signatures)
            if graph is None:
                if export is not None:
                    export.append([n, code, None])
                stats['triangle_free'] += 1
                continue
            maximum = max(maximum, len(graph))
            if len(graph) <= 9:
                labels = list(range(len(graph)))
                stats['small'] += 1
            else:
                labels = greedy_pool_coloring(graph)
                if labels is None:
                    require(n == 9 and code in TWO_DISTANCE_COLORS, 'missing pool coloring')
                    labels = list(map(int, TWO_DISTANCE_COLORS[code]))
                    exceptions.add(code)
                else:
                    stats['greedy'] += 1
            require(len(labels) == len(graph) and all(0 <= c < 9 for c in labels),
                    'invalid pool labels')
            classes = [0] * 9
            for i, color in enumerate(labels):
                require(not (classes[color] & graph[i]), 'monochromatic diameter pair')
                classes[color] |= 1 << i
            if export is not None:
                edge_entries = ''.join(
                    '1' if graph[i] & (1 << j) else '0'
                    for i in range(len(graph)) for j in range(i)
                )
                export.append([n, code, [signatures, labels, edge_entries]])
    require(exceptions == set(TWO_DISTANCE_COLORS) and maximum == 144, 'exception census')
    require(stats['triangle_free'] == 198 and stats['small'] == 846 and stats['greedy'] == 7162,
            'pool census')
    # Integer endpoint of the trace inequalities in the proof, after clearing denominators.
    for n in range(17, 46):
        require(40*(n-10)*(n-1) - (5*n-20)**2 == 15*n*(n-16) > 0,
                'nonspherical spectral inequality')
    for r in range(1, 9):
        for n in range(2*r+1, 46):
            m = n-r-1
            difference = 36*(r+1)*m*(n-1) - (r*n+6*m)**2
            require(difference == n*r*((24-r)*n-24*(r+1)) > 0,
                    'spherical spectral inequality')
    print('General two-distance sets: 8210 affine bases checked; largest pool 144 vertices.')
    print('  Triangle-free bases: %d; pools of at most nine: %d; greedy: %d; supplied: %d.'
          % (stats['triangle_free'], stats['small'], stats['greedy'], len(exceptions)))


def simplex_profiles():
    return [(a, b) for a in range(10) for b in range(10-a) if a+b]


def profile_pair_at(shape, other, low, high):
    def vector(row):
        a, b = row
        return [0] * (9-a-b) + [low] * a + [high] * b
    u, v = vector(shape), vector(other)
    s, t = sum(u), sum(v)
    p, q = 6*s, 6*t
    a = 10 * (s*s - sum(x*x for x in u))
    b = 10 * (t*t - sum(x*x for x in v))
    minimum_dot = u[-1]*v[-1] + sum(x*y for x, y in zip(u[:-1], reversed(v[:-1])))
    z = 100*minimum_dot
    e1, e2, e3, e4 = p*q, b*p*p + a*q*q - 2*a*b, a*b*p*q, (a*b)**2
    return (e1-4*z, e2-3*z*e1+6*z*z,
            e3-2*z*e2+3*z*z*e1-4*z**3, e4-z*e3+z*z*e2-z**3*e1+z**4)


def exact_polynomial(values):
    # Newton forward differences at 0,1,...; all returned coefficients are scaled by degree!.
    degree = len(values)-1
    scale = factorial(degree)
    coefficients = [0] * (degree+1)
    basis = [1]
    for k in range(degree+1):
        for i, value in enumerate(basis):
            coefficients[i] += value * (scale//factorial(k)) * values[0]
        basis = [a - k*b for a, b in zip([0] + basis, basis + [0])]
        values = [y-x for x, y in zip(values, values[1:])]
    return coefficients


def negative_profile_certificate(shape, other, left=(0, 1), right=(1, 1), depth=0):
    # Interpolate four homogeneous polynomials on the cone between these two rays.
    sample = [profile_pair_at(shape, other, left[0]+j*right[0], left[1]+j*right[1])
              for j in range(10)]
    for k in range(4):
        poly = exact_polynomial([s[k] for s in sample[:2*k+3]])
        require(sum(c * 9**i for i, c in enumerate(poly)) == factorial(2*k+2)*sample[9][k],
                'independent interpolation value')
        if max(poly) <= 0 and min(poly) < 0:
            return 1, depth
    require(depth < 12, ('unresolved profile interval', shape, other, left, right))
    mid = (left[0]+right[0], left[1]+right[1])
    require(min(profile_pair_at(shape, other, *mid)) < 0, 'unresolved internal profile ratio')
    first = negative_profile_certificate(shape, other, left, mid, depth+1)
    last = negative_profile_certificate(shape, other, mid, right, depth+1)
    return first[0]+last[0], max(first[1],last[1])


def verify_three_distance_simplex():
    histogram = Counter()
    exception_count = 0
    max_depth = 0
    for first, second in combinations_with_replacement(simplex_profiles(), 2):
        if first in ((0, 5), (5, 0)) and second in ((0, 5), (5, 0)):
            exception_count += 1
            continue
        leaves, depth = negative_profile_certificate(first, second)
        histogram[leaves] += 1
        max_depth = max(max_depth, depth)
    require(histogram == {1: 928, 2: 295, 3: 152, 4: 73, 5: 27, 6: 5, 7: 2}
            and exception_count == 3 and max_depth == 6, 'simplex profile count')
    supports = list(combinations(range(9), 5))
    color = {s: next(i for i in s if (i+1) % 9 in s) for s in supports}
    for s, t in combinations(supports, 2):
        require(color[s] != color[t] or len(set(s) & set(t)) >= 2, 'five-support coloring')
    print('Three-distance sets with a regular diameter 8-simplex: 1485 pairs of profiles checked;')
    print('  2445 exact polynomial sign intervals and the coloring of 126 five-subsets passed.')


# The two color strings use lexicographic trit words, with positive height first.
# All zero-height points and the eight anchors precede the chosen nonzero-height layer.
EIGHT_ANCHOR_COLORS = {
    1: (
        '333333333322222222222222222222222222222222222222222222222222111111111131113131111113'
        '131131111151114141111111111111111111111112121121111111111111111111111111111111111111'
        '111111111111111111111111111111111111111111444444333333333333303303033333222242224242'
        '020202002020202202202202022222002020202202020202555444444444030303003030303303050404'
        '000000000000000020202022020000000000000000001011010111110010101011010101010010101011'
        '010000000000000000000101010000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000001234567666866585755565658464644584444555545444544774448'
        '444848484444484445454544786668786833585558335533784833785533334848443348334833334433'
        '333333333333333333333333333333333333333333333333333333333333333333333378666878685258'
        '555822552278484278555222484844424842484222444222786822785522227848686848225522224822'
        '224822222222333333223222332222332222332222332222222233222222222222222222222222222222'
        '222222222222222222222222222222222222222222222222222222222222222222222222222222222222'
        '222222222222222222222222222222222222786668786851585558115511784844785551144848444448'
        '444841144441147868117855331178486868481155111148311148111131113333331131113333113333'
        '113331113311113111333111311178681678555515784868684811551111484411481111441178786868'
        '681155111178687868114878481155115811111148111178114811111111111133311333111111113311'
        '113311331111111111113311111111222222122112222212222212222211221111221122221122112221'
        '122211111111221111221122111111111111221111111122211211112211111111111111111111111111'
        '111111111111111111111111111111111111111111111111111111111111111111111111111111111111'
        '111111111111111111111111111111111111111111111111111111111111111111111111111111111111'
        '111111111111111111111111111111111111111111111111111111111111111111111111111111111111'
        '111111111111111111111111111111111111786668786850585558505550784844785540444848444448'
        '444840444440447868037855330378486868480355030348300048030330033333330030003333003333'
        '003330003303003003333000300378680678555505784868684802550202484400480202440278786868'
        '680055020078687868004878480055025800000048020078024800000002020033300333020020023302'
        '003302330000000202003302020200222222022002222202222202222200220200220222220022022220'
        '022202002002220200220222000000020200220202020022200220022202020200786806785555057848'
        '686848445504414844044844444444787868686800553300786878683048784800553358003000483330'
        '780348003000033300333303333300333333030033333300000033030033030303007878686868505555'
        '507868786840487848005544580040004844407844480040004444007868786830087868005533550030'
        '004878460000580000000048034800000058000000000300000033003033333300300032000033033300'
        '300033000000000200000033300032000000222202222220222222222072222200200022220022222222'
        '002220202222220020002220002202220020002200000000020000002220002200000002200220002220'
        '002100000011111101100111110111110111110111111011111111011111111101111100111111111071'
        '111100100011110011110111001111011111110111010011110111111011111111107111110010001111'
        '001111111100111010111111001000111000110111001000110000000001000000111000110000000110'
        '111000111000110000001111011111111111110001101110001110001100000000000600080000000000'
        '000000000000080000040000000000000000070800000000000000000000080000000000000000080000'
        '000000000000000000000000000000000000000000000000000800000000000000000800000000000000'
        '000008000000000000000800007000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000000000000000000000008000000000000000008000000000000000000'
        '080000000000000008000070000000000000000000000000000000000000000000000008000000000000'
        '000800007000000000000000000000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000000000000000000000000000000000000000000000000000000000000'
        '00000000'
    ),
    2: (
        '333333333322222222222222222222222222222222222222222222222222444441333311331111331331'
        '111111111122112211111111111111111111111112222122111111111111111111111111111111111111'
        '111111111111111111111111111111111111111111444444333333333333333333333333000022002222'
        '000002000000002002000000022022000000002002000002055044444444033333001133113333022222'
        '000000200020000000000010010010001000001100001111111111110011111111110111110011111111'
        '110010001000001100000000000000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000000000000000000000000000000000000000000000000000000000000'
        '000000000000000000000000000001234567667755557766444444776655333333337766554422222222'
        '22776655443311111111111111776655443322000000000020003020202020200077665544332211'
    ),
}


def verify_eight_anchors():
    counts = Counter()
    for word in product(range(3), repeat=9):
        if 9*dot(word, word) == 81 + (sum(word)-3)**2:
            counts[(word.count(1), word.count(2))] += 1
    require(counts == {(2, 2): 756, (5, 2): 756, (6, 3): 84}, 'full simplex trit profiles')

    layers = {}
    for word in product(range(3), repeat=8):
        s = sum(word)
        if not s:
            continue  # would complete a nine-vertex diameter simplex
        discriminant = 81 - 6*s - 8*dot(word, word) + s*s
        if discriminant < 0:
            continue
        sf, height = squarefree_height(discriminant)
        layer = layers.setdefault(sf, [])
        for k in ((height, -height) if height else (0,)):
            layer.append((word, s, k))
    for i in range(8):
        layers[0].append((tuple(3*int(i==j) for j in range(8)), 3, 0))
    expected = {0: 624, 1: 3248, 2: 128, 3: 112, 5: 576,
                17: 688, 33: 58, 41: 156, 57: 56}
    require({sf: len(group) for sf, group in layers.items()} == expected, 'height layer counts')
    for sf in sorted(layers):
        pool = layers[0] if sf == 0 else layers[0]+layers[sf]
        if sf in EIGHT_ANCHOR_COLORS:
            labels = list(map(int, EIGHT_ANCHOR_COLORS[sf]))
        else:
            labels = [8 if sf == 33 and x.count(1) == 8 else x.index(max(x)) for x, _, _ in pool]
        require(len(labels) == len(pool) and all(0 <= c < 9 for c in labels), 'height layer labels')
        for color in range(9):
            part = [point for point, label in zip(pool, labels) if label == color]
            for (u, s, k), (v, t, h) in combinations(part, 2):
                # 24 times the squared distance from the orthogonal projection and height.
                distance = 8*sum((a-b)**2 for a, b in zip(u, v)) - (s-t)**2 + sf*(k-h)**2
                require(distance != 144, 'monochromatic diameter in height layer ' + str(sf))
    print('Squared distances 2, 4, 6 with eight diametral anchors: all nine height pools passed;')
    print('  the largest has 3872 possible positions including the anchors.')


# Nonplanar pool at anchor type (two nonzero entries, both equal to two) and squarefree part 7.
SEVEN_ANCHOR_HARD = (
    '222222222288888888887788888885868888888600000000000000000000000000000011111111111111'
    '111111111111111103003360002222220000000000000000000000000000000000000000000011111111'
    '111111111111111111111100000000000000000000000000000001026453033335573337443444433557'
    '333553374434433444433767355757673763375454444444433552323252228232822242233552226282'
    '222762376222522262222242222232822252228222822222222222222262228222222282222222222262'
    '222222222225533555344333344555544734475746633335555553344003374554474447674444474667'
    '355757644767676447433232355252523780044222544228424282844222376005522255522760044227'
    '400330044225500284422442244006626262655222644224422660033235525288424222244226626262'
    '855222244224422220000330053334400434433557600004400006365440073552800004400760000260'
    '026000000000000660000000000835524006600000000113311531133781154781143114478113378115'
    '578781173117378117311447878117311731175781174787811731123231125282311271123281125112'
    '428281122231678112328112516271123112711111125111128112211221111112626281126281126112'
    '611111123112528112428281122112626281122281122112211117800780018001315001400007600760'
    '013150076001315001400140000001600001600160000000000007300750013150078001315001400140'
    '000007600131500001400000000160016000000160000000000000000180000180018000000000000160'
    '016000000160000000000000000000000000000000000000000000000000000000000000000000000000'
    '000000000000000000000000000000000000000000000000000000000000000000000000000001111111'
    '111111111111111111111111111111111111111111111111116111116111111111111111111111111111'
    '111111111111111111100000000000000000000000000000011000000000000000000000000110000000'
    '0160000160011000000000000000000000000000000000000000000'
)


def squarefree_height(value):
    height = isqrt(value)
    while height and value % (height*height):
        height -= 1
    return (value // (height*height), height) if height else (0, 0)


def verify_seven_anchors():
    words = []
    records = []
    for u in product(range(3), repeat=7):
        r = sum(u)-3
        delta = 63 + r*r - 7*dot(u, u)
        if any(u) and delta >= 0:
            kind = (7-u.count(0), u.count(2))
            records.append((len(words), r, delta, kind))
            words.append(u)
    # In a pool the record (w,r,a,k) references word w and the two signed height coordinates.
    anchors = []
    for i in range(7):
        anchors.append((len(words), 0, 0, 0))
        words.append(tuple(3*int(i==j) for j in range(7)))
    inner = [bytes(dot(u, v) for v in words) for u in words]

    def diameter_graph(points, d0, sf):
        graph = [0] * len(points)
        # Use distances of the perpendicular and in-plane coordinates directly.
        for i, (word_i, r, a, k) in enumerate(points):
            row = inner[word_i]
            q = row[word_i]
            for j in range(i):
                word_j, t, b, h = points[j]
                plane = 7*(q + inner[word_j][word_j] - 2*row[word_j]) - (r-t)**2
                perpendicular = (a-b)**2 + sf*(k-h)**2
                if d0*plane + perpendicular == 126*d0:
                    graph[i] |= 1 << j
                    graph[j] |= 1 << i
        return graph

    def check_labels(graph, labels):
        require(labels is not None and len(labels) == len(graph) and all(0 <= c < 9 for c in labels),
                'missing seven-anchor coloring')
        parts = [0] * 9
        for i, color in enumerate(labels):
            require(not (parts[color] & graph[i]), 'monochromatic seven-anchor diameter')
            parts[color] |= 1 << i

    planar = [(w, r, 0, 0) for w, r, delta, _ in records if delta == 0] + anchors
    graph = diameter_graph(planar, 1, 0)
    labels = greedy_pool_coloring(graph)
    check_labels(graph, labels)
    require(len(planar) == 42 and len(set(labels)) == 7, 'planar seven-anchor case')
    types = sorted({kind for _, _, delta, kind in records if delta > 0})
    histogram = Counter()
    largest = 0
    positions = 0
    hard = False
    for kind in types:
        used, twos = kind
        u0 = (2,)*twos + (1,)*(used-twos) + (0,)*(7-used)
        w0 = words.index(u0)
        r0 = sum(u0)-3
        d0 = 63 + r0*r0 - 7*inner[w0][w0]
        require(d0 > 0, 'distinguished point lies in the anchor plane')
        pools = {0: []}
        for w, r, delta, candidate_type in records:
            if delta and candidate_type < kind:
                continue
            common_far = sum(u == v == 0 for u, v in zip(words[w], u0))
            for shortfall in range(3):
                if shortfall == 0 and common_far >= 6:
                    continue
                a = r0*r - 7*inner[w0][w] + 21*shortfall
                value = d0*delta - a*a
                if value < 0:
                    continue
                sf, height = squarefree_height(value)
                for k in ((height, -height) if height else (0,)):
                    pools.setdefault(sf, []).append((w, r, a, k))
        pools[0].extend(anchors)
        pools[0].append((w0, r0, d0, 0))
        for sf in sorted(pools):
            points = pools[0] if sf == 0 else pools[0]+pools[sf]
            graph = diameter_graph(points, d0, sf)
            if (kind, sf) == ((2, 2), 7):
                require(len(points) == 1651, 'seven-anchor supplied label count')
                labels = list(map(int, SEVEN_ANCHOR_HARD))
                hard = True
            else:
                labels = greedy_pool_coloring(graph)
                require(labels is not None, 'unresolved seven-anchor pool')
                histogram[len(set(labels))] += 1
            check_labels(graph, labels)
            positions += len(points)
            largest = max(largest, len(points))
    require(len(types) == 20 and histogram == {7: 249, 8: 5, 9: 7} and hard
            and positions == 58467 and largest == 2213, 'seven-anchor pool counts')
    print('Squared distances 2, 4, 6 with seven diametral anchors: all 262 nonplanar pools')
    print('  and the 42-point planar pool passed. The largest nonplanar pool has 2213 points.')


# Integer coordinates in ambient dimension eight; row indices below start at zero.
PARTITION_POINTS = (
    (-523186, 300311, 159958, 112246, 62956, -32006, 36478, -20913),
    (29645, -192793, 98373, 73839, 15227, -532431, 227907, 112201),
    (12335, -519491, 221929, 180264, -797, 22836, 194019, -48902),
    (2693, -181435, 99524, -17066, 14408, 12093, 48232, -590269),
    (-68805, -48740, -39448, -639155, 75663, -48796, 48996, -54818),
    (-46810, 20926, -51004, -41906, -488601, 268921, 247523, 136700),
    (-55321, -56818, -629002, 141980, -19828, 86396, -2477, 54553),
    (-179975, -223841, -70816, -21368, -30243, 8609, -554270, 165234),
    (436565, 270858, 141941, 78715, -11041, 4235, -208643, 77511),
    (201320, 131367, 49552, 27838, 451376, 266099, 88288, 185053),
    (-42351, -106120, 91441, 72266, 478054, 264418, 206445, 143348),
    (62352, -117307, 34692, -44876, -46700, 14979, -589617, 169177),
    (442058, 285807, 138441, 83972, -18277, -5970, -185451, 24975),
    (-52980, 62947, -77791, -65733, 506013, 260712, 168815, 173997),
    (-544972, 252771, 161336, 127774, -11808, -77682, -81312, -25204),
    (192240, 120159, 63950, 35305, -3343, -539927, 93878, 159384),
    (-177621, -367018, 87758, 79811, -22101, 11618, -469661, 124983),
    (176120, 149218, -12358, 49313, 9068, 5030, -107026, -556850),
    (-60341, -52938, -24424, -643797, -6722, -5603, 88600, 62860),
    (146635, -53580, 99648, -28811, -448358, 240767, 203267, 137689),
    (-30330, -13739, -623456, 138847, -84908, -44005, 76200, -72974),
    (-537997, 252618, 155257, 129988, -18594, 99206, -41074, 88879),
    (-68329, 55096, -65220, -59464, 32171, -580221, 173286, 146807),
    (4420, -536528, 215464, 180652, 41366, -20370, 134624, -78683),
    (-55575, 69616, -48753, -46523, 30978, -2546, -31509, -622253),
    (-71087, -87347, -30775, -645046, -86485, 44593, -36713, -64487),
    (110389, 160083, -23981, 60845, -464137, 251522, 140678, 155093),
    (-45447, -68720, -633365, 125202, 63737, -48968, -10791, 38502),
)

PARTITION_UPPER = (
    (8, 12, 19, 26), (0, 14, 22), (1, 15, 23), (7, 11, 16), (5, 21),
    (3, 4, 18, 25), (2, 9, 10), (6, 13, 27), (17, 20, 24),
)


def maximal_short_sets(distances, squared_limit):
    # Insert vertices one at a time. A former class extends exactly when all its
    # vertices are short from the added vertex.
    sets = [0]
    for i, row in enumerate(distances):
        short = sum(1 << j for j, v in enumerate(row[:i]) if v < squared_limit)
        sets += [members | (1 << i) for members in sets if not (members & ~short)]
    lookup = set(sets)
    return [members for members in sets if not any(
        (members | (1 << i)) in lookup
        for i in range(len(distances)) if not (members & (1 << i)))]


def admits_cover(n, classes, slots):
    through = [[part for part in classes if part & (1 << i)] for i in range(n)]

    @lru_cache(None)
    def visit(left, k):
        count = left.bit_count()
        if count <= k:
            return True
        if k == 0:
            return False
        maximum = max((left & part).bit_count() for part in classes)
        needed = max(1, count-(k-1)*maximum)
        if needed > maximum:
            return False
        best = None
        for v in range(n):
            if not left & (1 << v):
                continue
            choices = {left & part for part in through[v]
                       if (left & part).bit_count() >= needed}
            if not choices:
                return False
            if best is None or len(choices) < len(best):
                best = choices
        return any(visit(left ^ part, k-1) for part in sorted(best))

    result = visit((1 << n)-1, slots)
    return result, visit.cache_info().currsize


def verify_quantitative_example():
    vertices = PARTITION_POINTS
    n = len(vertices)
    require(n == len(set(vertices)) == 28 and all(len(v) == 8 for v in vertices),
            '28 distinct eight-dimensional points')
    require(matrix_rank([[a-b for a, b in zip(v, vertices[0])] for v in vertices[1:]]) == 8,
            'quantitative example affine rank')
    distances = [[sum((a-b)**2 for a, b in zip(x, y)) for y in vertices] for x in vertices]
    pairs = list(combinations(range(n), 2))
    total, threshold = 1000001796601, 857606308611
    require(max(map(max, distances)) == total and
            [(i,j) for i,j in pairs if distances[i][j] == total] == [(1,6)],
            'diameter of the quantitative example')
    require([(i,j) for i,j in pairs if distances[i][j] == threshold] == [(3,18)],
            'unique tight pair in the upper partition')
    classes = maximal_short_sets(distances, threshold)
    require(Counter(c.bit_count() for c in classes) == {3: 43, 4: 7},
            'maximal strict classes at the bottleneck')
    require(admits_cover(n, classes, 9) == (False, 1627), 'nine short sets cover the example')
    # Primal and dual certificates for the fractional chromatic number, both scaled by 14.
    class_weights = (
        0, 12, 0, 0, 0, 0, 1, 1, 0, 0, 0, 12, 7, 3, 1, 0, 2, 10, 2, 0, 2, 0, 1, 4, 1,
        0, 13, 0, 0, 0, 0, 6, 0, 1, 0, 0, 0, 0, 2, 5, 7, 2, 6, 6, 0, 0, 7, 0, 7, 0,
    )
    vertex_weights = (6, 2, 6, 2, 7, 4, 2, 3, 2, 8, 0, 8, 2, 4, 4, 8, 3, 10, 3, 4, 2, 4, 4, 4, 2, 3, 6, 8)
    ordered = sorted(classes)
    require(len(class_weights) == len(ordered) and len(vertex_weights) == n and
            min(class_weights) >= 0 and min(vertex_weights) >= 0, 'fractional coloring dimensions')
    require(sum(class_weights) == sum(vertex_weights) == 121 and
            all(sum(w for part, w in zip(ordered, class_weights) if part & (1 << i)) >= 14
                for i in range(n)) and
            all(sum(w for i, w in enumerate(vertex_weights) if part & (1 << i)) <= 14
                for part in ordered), 'fractional chromatic number 121/14')
    require(sorted(i for part in PARTITION_UPPER for i in part) == list(range(n))
            and len(PARTITION_UPPER) == 9, 'upper partition')
    require(max(distances[i][j] for part in PARTITION_UPPER for i,j in combinations(part, 2))
            == threshold, 'nine-part upper diameter')
    ten = [tuple(i for i in part if i != 18) for part in PARTITION_UPPER] + [(18,)]
    require(all(distances[i][j] < threshold for part in ten for i,j in combinations(part, 2)),
            'ten-color upper witness for the threshold graph')
    require(9260**2*total < 10000**2*threshold < 9261**2*total,
            'relative diameter between 0.9260 and 0.9261')
    require(9260695264**2 * total < 10**20 * threshold < 9260695265**2 * total,
            'ten-decimal lower bound in the paper')
    # Original combinatorial seed: K7 with a doubled Hamiltonian cycle.
    endpoints = [frozenset(((t-h) % 7, (t+h) % 7)) for h in (1,1,2,3) for t in range(7)]
    E = {(i,j) for i,j in pairs if endpoints[i] & endpoints[j]}
    colors = [t for _ in range(4) for t in range(7)]
    for j in range(7):
        colors[7+(2*j) % 7] = 7+j%2 if j < 6 else 9
    require(len(E) == 189 and all(colors[i] != colors[j] for i,j in E), 'incidence seed coloring')
    require(all(any((i,j) in E for i,j in combinations(group,2))
                for group in combinations(range(28),4)), 'four pairwise disjoint seed edges')
    print('28 integer points: exact nine-part squared bottleneck 857606308611, diameter squared')
    print('  1000001796601. The threshold graph needs ten colors; the diameter graph needs two.')


def verify_cyclic_cliques():
    # Sum 19 with every adjacent pair of cliques containing at most nine vertices.
    size_patterns = 0
    for bars in combinations(range(1, 19), 4):
        cuts = (0,) + bars + (19,)
        m = [b-a for a, b in zip(cuts, cuts[1:])]
        if max(m[i]+m[(i+1)%5] for i in range(5)) > 9:
            continue
        shared = [m[i]+m[(i+1)%5]+m[(i+2)%5]-10 for i in range(5)]
        require(min(shared) >= 0 and sum(shared) == 7 and
                all(m[i]-shared[i]-shared[(i-2)%5] == 1 for i in range(5)),
                'Lorentz-space dimension allocation')
        size_patterns += 1
    # Signed monomials in the determinants of the weighted cycle and its four-vertex path.
    def determinant_terms(order, edges):
        labels = {tuple(sorted(e)): i for i, e in enumerate(edges)}
        terms = Counter()
        for perm in permutations(range(order)):
            factors = [labels.get(tuple(sorted((i, j)))) for i, j in enumerate(perm)]
            if None in factors:
                continue
            sign = (-1)**sum(perm[i] > perm[j] for i,j in combinations(range(order),2))
            terms[tuple(sorted(factors))] += sign
        return terms
    cycle = [(i,(i+1)%5) for i in range(5)]
    require(determinant_terms(5, cycle) == {(0,1,2,3,4): 2},
            'weighted five-cycle determinant')
    require(determinant_terms(4, cycle[:3]) == {(0,0,2,2): 1},
            'weighted four-vertex path determinant')
    require(size_patterns > 0, 'no weight patterns checked')
    print('Cyclic clique construction: Lorentz dimension identities checked for',
          size_patterns, 'size patterns, and both determinant identities passed.')


def set_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def large_anchor_cliques(rows, minimum):
    # Bron--Kerbosch with a pivot. Only maximal cliques of the requested order can be returned.
    out = []
    def extend(chosen, possible, earlier):
        if len(chosen) + possible.bit_count() < minimum:
            return
        union = possible | earlier
        if not union:
            out.append(chosen)
            return
        pivot = max(set_bits(union), key=lambda v: (rows[v] & possible).bit_count())
        for v in set_bits(possible & ~rows[pivot]):
            bit = 1 << v
            extend(chosen+(v,), possible & rows[v], earlier & rows[v])
            possible ^= bit
            earlier |= bit
    extend((), (1 << len(rows))-1, 0)
    return out


def necessary_coincidences(rows):
    n = len(rows)
    cliques = large_anchor_cliques(rows, 8)
    if any(len(c) >= 10 for c in cliques):
        return ()  # no realization of a ten-clique
    forced = []
    for anchors in cliques:
        if len(anchors) != 9:
            continue
        mask = sum(1 << v for v in anchors)
        other = list(set_bits(((1 << n)-1) ^ mask))
        lists = {v: mask & ~rows[v] for v in other}
        witnesses = [(v,) for v in other if lists[v].bit_count() <= 1]
        witnesses.extend((v,w) for v,w in combinations(other,2) if not lists[v] & lists[w])
        for witness in witnesses:
            moves = tuple((v,a) for v in witness for a in set_bits(lists[v]))
            forced.append((len(moves), moves))
    if forced and min(forced)[0] <= 2:
        return min(forced)[1]
    for anchors in cliques:
        if len(anchors) != 8:
            continue
        mask = sum(1 << v for v in anchors)
        other = list(set_bits(((1 << n)-1) ^ mask))
        lists = {v: mask & ~rows[v] for v in other}
        graph = {v: [w for w in other if rows[v] & (1 << w) and not lists[v] & lists[w]]
                 for v in other}
        singletons = {v for v in other if lists[v].bit_count() == 1}
        for root in singletons:
            queue = [(root, 0)]
            parent = {queue[0]: None}
            for state in queue:
                v, parity = state
                if v in singletons and parity:
                    path_members = set()
                    while state is not None:
                        path_members.add(state[0])
                        state = parent[state]
                    moves = tuple((w,a) for w in sorted(path_members) for a in set_bits(lists[w]))
                    forced.append((len(moves), moves))
                    continue
                for w in graph[v]:
                    next_state = (w, 1-parity)
                    if next_state not in parent:
                        parent[next_state] = state
                        queue.append(next_state)
    return min(forced)[1] if forced else None  # None records an unresolved case.


def identify_with_anchor(rows, v, anchor):
    require(v != anchor and not rows[v] & (1 << anchor), 'invalid identification')
    new = list(rows)
    new[anchor] |= new[v]
    for w in set_bits(new[v]):
        new[w] |= 1 << anchor
    return tuple((row & ((1 << v)-1)) | ((row >> (v+1)) << v)
                 for i, row in enumerate(new) if i != v)


def verify_fold_obstruction():
    points = PARTITION_POINTS
    b = 857606308611
    start = tuple(sum(1 << j for j,y in enumerate(points)
                      if sum((a-c)**2 for a,c in zip(x,y)) >= b) for x in points)
    require(sum(row.bit_count() for row in start) == 2*272, 'full threshold edge count')

    @lru_cache(None)
    def exclude(rows):
        moves = necessary_coincidences(rows)
        require(moves is not None, 'unresolved diameter-realization branch')
        return all(exclude(identify_with_anchor(rows, v, a)) for v, a in moves)
    require(exclude(start) and exclude.cache_info().currsize == 719,
            'full threshold graph exclusion')
    print('Full threshold graph: 719 exact graph states exclude a realization by diameter pairs.')


# In each row bit j means that distance to vertex j must equal the diameter.
SPARSE_TARGET_ROWS = (
    244814804, 222134176, 255259089, 207486688, 146529125, 163839898, 65881373,
    90093103, 191186039, 233801915, 240077290, 233498170, 179593407, 131750062,
    244759934, 221137597, 172885883, 248114869, 229758927, 24358618, 44855455,
    199007062, 128659432, 242645617, 74230758, 217281861, 197586575, 111664959,
)

SPARSE_DELETION_COLORINGS = """
8180784632253461607826710534
0555087736133161428824052847
3555483611032160628876752847
6453487625511762138806423807
2444587721123163608806340857
6555387716314364208812450827
4230287653344761608856210857
3444587721122163608806340857
8444576620023083817728341756
0444587731133162608826240857
2555478830023061632716154478
4230287653345761608846210857
0141587634433762618826200857
3240867514431852518675200367
3555487216421760218803054837
0666583721134174728837460850
6340833154415862208576720157
6250284233154361508876710847
6050487702253263518816301847
4332185603145160628876702857
6551387722504264018806451837
3340587614432762618816200857
6350487712253263518816300847
2250384615544261608876710837
6653482115512460038873607827
6552387740044061528816152837
5863867421141752038605823407
5443867231121750038406845267
6350487712251263518836300847
6353487711502162038803256847
6050487712253263518816300847
6450487712253263518816300847
6425877312231861058675400374
6554587732211263148806534807
4120382652345361608876710857
6250287543354761508836210847
6422587723311364108806420857
6540587732244261408836510837
6453487725511562138806423807
4653687725411452138804623807
6552487723311365108806520847
6555387721124164058826400837
6575578831133160427724602548
6540587732243261408846510837
6252857043304761128435816047
6455387702211264108806455837
2160867745545821308643210637
6353384411042160528876702857
4565580732241273718807631806
6243832054405861128573716057
4151381600542062618876257837
6352487225511763108806320847
6233587713511562408804620847
6455387722511264108806450837
6455487721153160038826403827
6250287743350361508846210847
6354487715511463208802630827
6156187742254260538836103847
6251287743354361508806210847
6255387741144162508806250837
5468867721122154308603540837
5243867734411852108306530267
6250287743354361508806210847
6555487731133160028826502847
6554487731133160028826502847
3126877540034051548275826176
6522887714411465308603520837
4555282611043160638876753827
6555187710034064328836452817
6555087730034064128836452817
6333867740084051528625132847
6350487712254263518816300847
4666387722141231508805360857
6555487723312364108816450827
6555087731134164028836452807
6555087731134164208836450827
5440867732233251108865410867
6250187743354362508816120847
6555487731133160028824652847
6151087743354362518826200847
5666083721154174738837460820
6150837345524761208426810347
6550847143313862208476520147
6550827742134861308436510247
4550847136413862208374520137
6555387722384364018620451807
6513847722014865138423600547
7134068853325671246524710058
6040867754435862108526211357
2150841635523864618376700437
6140857732233861508425640157
6512837741104865038403622547
7343368851145170426527602358
4562867701101845328603462537
6150827745534861308430612247
1240877654435862608576120357
2130485653355261608876710847
4555380611042160628876752837
3150486622352361508873710847
6555483311032160328876752847
5666342711051070722487863348
3424866512230851508675710467
6555483221121060038873756847
4130278653345261607786810758
2150481635523461608876710837
4333578610042062617786238758
4150842635523861608476710237
5435487626032760318815401827
6150284233254361508876710847
6453487225522761138806413807
6453478825511862137706423708
6453487225511762138806423807
6354487215511763028802634807
2160867845545721308643210837
4513866722012845138763400567
6220478853355361107786210748
5362487416611753028805432807
2150483705533271708862617846
6352487425511763108806320847
6555387700024064218826451837
3666587744531541208802160827
6333487750055061528826132847
6555078821134164322736450078
6555487710023063218821356847
6555187740034064328836452817
6555287740034061348836154827
5160867224424851308673510237
6040877254423863108576311275
6555387700304364128826452817
6555487723312363108816450827
4555387716412462608814250837
6150287743254261538836100847
6474478825022560315713601438
5324867711021853248164500367
6555487723322361108813650847
6150287743254261508836310847
5160187746633454308825160827
6555487721122060038813651847
6555387700324364218826451807
4333187657145760628826032857
0444587711003163628826342857
6555487722613263108816350847
6555482112013260038876753847
6555387711024164208826450837
5140867733823851208426540167
2160837755645821408643260137
6555487722313263108816350847
5444867723311252108605840367
6555387722314264108816450837
5666381700254074718827462832
4555378816341460217702053728
0666587744504502138831263817
6555487731103160028826452837
6555387722314264018816453807
6444367720082051528816145837
6555487722131261308803650847
6454478821153160037726503728
5262287743364351608815160847
6555387721104164028826450837
6555387722304364018826451807
6555387722374364018826451807
6250287743353361508846210847
3260287754364341608853210857
6474478811055160235732603428
6220487753355361108856210847
6352487705501463128801632817
6250287743351361508846210847
2240867514433851508675210367
5420877612253864608176310473
3666587714531440218802065827
6354487715511263028802634807
6434478823311562105507620478
3240278654435861607786210758
5314877622012853148574800376
6452487735511363128806432807
3160482706632471708857514825
2160867745545821308643210837
6352487725511463108806320847
3666587744534511028820162807
3666587744534502108821260817
7363378841164150625427502348
3260287754365341608843210857
4262587716611430328804033857
6050867743154832508426211347
3666587744534501028820162807
5777681401652142308803276834
6250287743354361518816200847
6555178843324360240726051178
5242867734411853108306530267
6555487722312363108813650847
6555487721122160038803650847
6555487731133160028826452807
4130187653345767628826102857
6555387721124164008826450837
6555078832214264131736450078
2160837754455821608643260137
6555487720023063318826351847
6442867035103851028376412037
7666483112215275038837560840
5412867731103854038306522467
6152287743354361508806012847
6150187745533464308826100827
5160867732233851408624510047
6555387722314264108816453807
4130287653345261678876100857
7363358811062172644745200358
7363358811062172644754200358
6243378810041062415576253378
5463867712211254038603548807
6535578811234164307706422578
5243388701151672706487243386
4513867722012845138663400567
8130684203324671706858517245
2343367814420781805568510367
3411755802230284807658716456
6352487705500463128811632817
6250287743354361508816210847
6150847732253261508346810437
8555476631133180027728852746
6252487015513763028810306847
8555476620013083127728358746
6150847735523861208324610437
7565583326631472018804721804
6553487721122160038806553847
5545362711042170726687808638
6444867725122151308603840837
6555487731133160028826452847
5160867732233851408624510147
6050087743352362518816241847
7564583216611373048807524802
6555387720014064128826453837
5443867721101852038605423667
1230877643344862608576120575
3240287654455361608876210877
"""


def verify_sparse_target():
    rows = SPARSE_TARGET_ROWS
    n = len(rows)
    points = PARTITION_POINTS
    adjacency = [[(row >> j) & 1 for j in range(n)] for row in rows]
    require(n == 28 and all(0 <= row < 2**n for row in rows) and all(not adjacency[i][i] for i in range(n)) and
            all(adjacency[i][j] == adjacency[j][i] for i,j in combinations(range(n),2)), 'target graph')
    edges = [(i,j) for i,j in combinations(range(n),2) if adjacency[i][j]]
    require(len(edges) == 234 and all(sum((a-b)**2 for a,b in zip(points[i],points[j]))
                                      >= 857606308611 for i,j in edges), 'target edges')
    large = large_anchor_cliques(rows, 7)
    require(len(large) == 4 and max(map(len,large)) == 7, 'target clique number')
    classes = maximal_short_sets(adjacency, 1)
    require(Counter(c.bit_count() for c in classes) == {2: 6, 3: 102, 4: 8}
            and admits_cover(n, classes, 9) == (False, 15012), 'target nine-color obstruction')
    witnesses = SPARSE_DELETION_COLORINGS.split()
    require(len(edges) == len(witnesses), 'target deletion witnesses')
    for (i,j), text in zip(edges, witnesses):
        require(len(text) == n and all(c in '012345678' for c in text), 'deletion color range')
        require(text[i] == text[j] and all(text[s] != text[t] for s,t in edges if (s,t) != (i,j)),
                'target edge was redundant')
    print('Surviving 28-vertex target: clique number 7, chromatic number 10, all 234 edges critical.')


REFINED_POINTS = (
    (-50190772, 30925771, 18410599, 11242225, 6259858, -3323089, 6466086, -1555413),
    (5294199, -19884000, 9947305, 9186473, 2637014, -52335747, 20804239, 13346340),
    (2785676, -52164736, 22359913, 20512271, 1160815, 2462020, 13670836, -5463909),
    (996554, -17279951, 9515378, -236605, 3397161, -1522928, 3263659, -59537707),
    (-3853641, -4670234, 362092, -63667604, 5571751, -5160513, 6443840, -5961292),
    (-2569277, 2410012, -1848202, -2024458, -50030996, 26881656, 24529867, 10616184),
    (-6099509, -3397213, -61727184, 11596881, -2663101, 10339443, 11653, 5177832),
    (-18232937, -16775207, -6267074, -4841280, -3943006, 1858572, -56592224, 15913813),
    (44930680, 29171635, 13701786, 8949343, -807887, 677627, -21507252, 6984835),
    (21529438, 14098120, 2609561, 2592314, 44560696, 28144199, 8873299, 17482298),
    (-2016638, -9951929, 10434471, 6760564, 47374619, 28273215, 19695864, 13758930),
    (6318166, -7094374, 4006183, -5405137, -4902999, 2547761, -59879650, 16214052),
    (45766906, 30455489, 13488859, 9436227, -1673923, -896100, -18889797, 1022446),
    (-2758476, 7047923, -5386157, -7837354, 49229129, 28263910, 17785433, 16288632),
    (-52840145, 27239424, 18477975, 12298955, -214627, -8370666, -5996856, -1976447),
    (21467415, 11766572, 6454924, 5106858, 308595, -53045617, 9072207, 17931373),
    (-17749068, -32776122, 9264046, 6861751, -1875963, 2287937, -48971083, 12323613),
    (18560789, 16234004, 1791178, 5419943, 2138734, -2020544, -10734597, -56414801),
    (-2809088, -4834937, 2056154, -63825476, -2859179, -412886, 10715571, 5365102),
    (16830796, -5739077, 12448182, 427199, -45695914, 23900171, 18890424, 10342252),
    (-2938376, -580272, -61708665, 11938769, -8561890, -3923368, 8208897, -5796455),
    (-51814802, 27195748, 17850115, 12890914, -1541511, 9853185, -2029626, 7055597),
    (-4587961, 5310520, -5374487, -5153746, 2842124, -57296239, 17565208, 16557022),
    (2417987, -53367772, 21451480, 19956035, 5442799, -1500508, 9515319, -6889490),
    (-3617404, 7805396, -4117732, -4722838, 3873421, -3317026, -2817243, -62813021),
    (-4453173, -7840259, 1350996, -64047091, -10611862, 3824516, -2001542, -7745080),
    (13616550, 15860328, -56785, 8206853, -47154554, 25301799, 14133544, 12478562),
    (-5148930, -4885620, -62848390, 10291603, 3423257, -4668184, -1853475, 848582),
)


REFINED_PARTITION = (
    (5, 12, 19, 26), (0, 14, 21), (7, 11, 16), (4, 18, 25), (2, 10, 23),
    (1, 15, 22), (3, 17, 24), (8, 9, 13), (6, 20, 27),
)


def verify_refined_embedding():
    points = REFINED_POINTS
    edges = [(i, j) for i, j in combinations(range(28), 2) if SPARSE_TARGET_ROWS[i] >> j & 1]
    require(len(edges) == 234 and len(points) == len(set(points)) == 28
            and all(len(row) == 8 for row in points), 'refined graph embedding dimensions')
    require(matrix_rank([[a-b for a, b in zip(row, points[0])] for row in points[1:]]) == 8,
            'refined embedding affine rank')
    distances = [[sum((a-b)**2 for a, b in zip(x, y)) for y in points] for x in points]
    diameter = max(map(max, distances))
    threshold = min(distances[i][j] for i, j in edges)
    require((threshold, diameter) == (8576825376162369, 10000000189461839),
            'refined minimum prescribed distance and whole diameter')
    require([(i, j) for i, j in combinations(range(28), 2) if distances[i][j] == diameter]
            == [(0, 11)], 'unique refined diameter pair')
    require(len(REFINED_PARTITION) == 9 and
            sorted(v for part in REFINED_PARTITION for v in part) == list(range(28)),
            'refined upper partition contains every vertex')
    require(max(distances[i][j] for part in REFINED_PARTITION for i, j in combinations(part, 2))
            == threshold, 'refined nine-part upper bound')
    require(92611150**2*diameter < 10**16*threshold < 92611151**2*diameter,
            'refined relative diameter')
    require(9261115059**2*diameter <= 10**20*threshold < 9261115060**2*diameter,
            'ten-decimal refined ratio in the paper')
    # Exact eight-coordinate simplex used after deleting any single prescribed edge.
    def numerator(a, k):
        return int(a < k) - k*int(a == k)

    for a, b in combinations(range(9), 2):
        square = sum(Q((numerator(a, k)-numerator(b, k))**2, 2*k*(k+1))
                     for k in range(1, 9))
        require(square == 1, 'unit simplex for edge-deletion realizations')
    print('Refined integer coordinates: the shortest of the 234 prescribed pairs exactly matches')
    print('  the optimal nine-part diameter, between 0.92611150 and 0.92611151 of the diameter.')


if __name__ == '__main__':
    import argparse
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', type=Path, help='write untrusted two-distance witnesses for independent checking')
    args = parser.parse_args()
    export = [] if args.export is not None else None
    verify_e8()
    verify_cube()
    verify_codes()
    verify_qutrit()
    verify_clifford_torus()
    verify_bipartite_threshold()
    verify_pentagon_extension()
    verify_ring31_extension()
    verify_srg()
    verify_two_distances(export)
    if args.export is not None:
        args.export.write_text(json.dumps(export, separators=(',', ':')) + '\n')
    verify_three_distance_simplex()
    verify_eight_anchors()
    verify_seven_anchors()
    verify_quantitative_example()
    verify_cyclic_cliques()
    verify_fold_obstruction()
    verify_sparse_target()
    verify_refined_embedding()
    print('All partial-result certificates passed. The ten-part goal remains open in this work.')
