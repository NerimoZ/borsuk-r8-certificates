#!/usr/bin/env python3
"""Independent audit. Reads untrusted data, never imports the submitted verifier.
Requirements: numpy, python-flint, igraph, scipy, sympy; nauty's geng on PATH.
Run verify_borsuk_r8.py --export witnesses.json first to enable set-by-set comparison.
"""
import argparse
import ast
import hashlib
import itertools as it
import json
import math
import shutil
import subprocess
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import igraph as ig
import numpy as np
from flint import fmpq_mat, fmpz_mat

HARD = (35992002560, 37624766464, 52756236800, 52765395712)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def literals(filename):
    """Only literal witness strings and point lists can cross this interface."""
    result = {}
    for node in ast.parse(Path(filename).read_text()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            name = node.targets[0]
            if isinstance(name, ast.Name) and name.id.isupper():
                result[name.id] = ast.literal_eval(node.value)
    return result


def pairs(n):
    return [(i, j) for j in range(n) for i in range(j)]


def distance_table(n, digits):
    d = np.full((n, n), 4, dtype=np.int64)
    np.fill_diagonal(d, 0)
    for x, (i, j) in zip(digits, pairs(n), strict=True):
        if x == '1':
            d[i, j] = d[j, i] = 2
    return d


def from_code(n, code):
    return distance_table(n, format(code, '0%db' % (n*(n-1)//2))[::-1])


def as_graph(d, distance):
    return ig.Graph(len(d), [(int(i), int(j)) for i, j in zip(*np.where(np.triu(d, 1) == distance))])


def graph_key(d):
    graph = as_graph(d, 2)
    image = graph.permute_vertices(graph.canonical_permutation())
    return tuple(sorted(tuple(sorted(e)) for e in image.get_edgelist()))


def gram_at_last(d):
    return (d[..., :-1, -1, None] + d[..., None, -1, :-1] - d[..., :-1, :-1]) // 2


def positive_ids(d):
    """Exact fraction-free symmetric elimination of a batch. No extension pruning."""
    a = gram_at_last(d)
    # Every intermediate entry is a minor of a matrix of order <=8, |entry|<=4.
    # Hadamard gives |minor| <= (4 sqrt(8))^8 = 268435456.
    # Twice its square fits int64. Verify exact division at every step.
    check(a.shape[1] <= 8 and np.max(np.abs(a)) <= 4, 'elimination input bound')
    ids = np.arange(len(d))
    divisor = np.ones(len(d), dtype=np.int64)
    while a.shape[1] and len(ids):
        ok = a[:, 0, 0] > 0
        ids, a, divisor = ids[ok], a[ok], divisor[ok]
        if a.shape[1] == 1 or not len(ids):
            break
        pivot = a[:, 0, 0]
        num = a[:, 1:, 1:] * pivot[:, None, None] - a[:, 1:, 0, None] * a[:, None, 0, 1:]
        check(not np.any(num % divisor[:, None, None]), 'inexact minor division')
        a, divisor = num // divisor[:, None, None], pivot
    return ids


def independent_basis_census(geng, records):
    result = []
    for n in range(2, 10):
        data = subprocess.run([geng, '-q', str(n)], check=True, capture_output=True).stdout.splitlines()
        width = n*(n-1)//2
        found = set()
        number = 0
        ij = pairs(n)
        ii, jj = zip(*ij)
        for k in range(0, len(data), 2048):
            lines = data[k:k+2048]
            # graph6 is a transport encoding. Each symbol holds six incidence digits.
            digits = [''.join(format(c-63, '06b') for c in line[1:])[:width] for line in lines]
            short = np.frombuffer(''.join(digits).encode(), dtype=np.uint8).reshape(-1, width) == 49
            block = np.zeros((len(lines), n, n), dtype=np.int64)
            block[:, ii, jj] = block[:, jj, ii] = 4 - 2*short
            ids = positive_ids(block)
            number += len(ids)
            found.update(graph_key(block[q]) for q in ids)
        expected = [graph_key(from_code(n, c)) for b, c, _ in records if b == n]
        check(number == len(found) == len(expected) and found == set(expected),
              f'nonisomorphic basis sets differ at size {n}')
        result.append([n, len(data), len(found)])
        print('basis', result[-1], flush=True)
    return result


@lru_cache(maxsize=None)
def words(b):
    return np.array([(1, *p) for p in it.product((2, 4), repeat=b)], dtype=np.int64)


def to_int_array(m):
    return np.array([[int(q) for q in row] for row in m.tolist()], dtype=np.int64)


def exact_pool(d):
    """Use the full bordered distance matrix. Test all words, then literally
    delete and insert a vertex in the small graph when the basis is exchangeable."""
    b = len(d)
    g = as_graph(d, 4)
    clique = g.clique_number()
    if clique < 3:
        return None
    border = np.ones((b+1, b+1), dtype=np.int64)
    border[0, 0], border[1:, 1:] = 0, d
    numerator, divisor = fmpq_mat(border.tolist()).inv().numer_denom()
    inverse = to_int_array(numerator)
    den = int(divisor)
    proposals = words(b)
    # Each proposed vector y=(1,d_1,...,d_b) gives (offset, barycentrics)
    # by the inverse of the bordered matrix. Zero residual means height zero.
    check(16*(b+1)**2*int(np.max(np.abs(inverse))) < 2**63, 'border arithmetic width')
    coords = proposals @ inverse
    at_height_zero = np.sum(proposals*coords, axis=1) == 0
    signatures = []
    bary = list(den*np.eye(b, dtype=np.int64))
    for y, row in zip(proposals[at_height_zero], coords[at_height_zero]):
        sig, coefficients = y[1:], row[1:]
        check(sum(map(int, coefficients)) == den, 'barycentric normalization')
        extended = g.copy()
        extended.add_vertices(1)
        extended.add_edges([(i, b) for i in range(b) if sig[i] == 4])
        if extended.clique_number() > clique:
            continue
        for i, coeff in enumerate(coefficients):
            if not coeff:
                continue
            sub = extended.induced_subgraph([v for v in range(b+1) if v != i])
            if sub.ecount() > g.ecount() and sub.clique_number() == clique:
                break
        else:
            signatures.append(''.join(map(str, sig)))
            bary.append(coefficients)
    return signatures, np.array(bary), den


def pool_audit(records, grams=None, lean_text=None):
    counts = Counter()
    detailed = []
    for b, code, export in records:
        d = from_code(b, code)
        computed = exact_pool(d)
        if computed is None:
            check(export is None, ('incorrect triangle-free skip', b, code))
            counts['clique_at_most_two'] += 1
            continue
        check(export is not None, ('dropped basis', b, code))
        expected, labels, edge_entries = export
        sigs, coords, den = computed
        check(len(sigs) == len(set(sigs)) == len(expected) and set(sigs) == set(expected),
              ('missing or extra point', b, code))
        # Apply the untrusted certificate's ordering only after proving set equality.
        idx = {sig: b+j for j, sig in enumerate(sigs)}
        u = coords[list(range(b)) + [idx[s] for s in expected], :-1]
        t = gram_at_last(d)
        check(16*b*b*int(np.max(np.abs(u)))**2 < 2**63, 'Gram arithmetic width')
        gram = u @ t @ u.T
        norms = gram.diagonal()
        dist = norms[:,None] + norms[None,:] - 2*gram
        scale = den*den
        direct = 4*scale
        check(np.array_equal(dist[:b,:b], d*scale), 'basis reconstruction')
        if expected:
            target = np.array([list(map(int, w)) for w in expected], dtype=np.int64)*scale
            check(np.array_equal(dist[b:,:b], target), 'basis-to-candidate distances')
        i, j = np.tril_indices(len(gram), -1)
        values = dist[i,j]
        check(np.all(values > 0), 'coincident points')
        edge = values == direct
        recorded = np.frombuffer(edge_entries.encode('ascii'), dtype=np.uint8)
        check(np.array_equal(recorded, edge.astype(np.uint8) + ord('0')),
              ('reference diameter edge set differs', b, code))
        check(all(type(label) is int for label in labels), ('noninteger color', b, code))
        c = np.array(labels)
        check(len(c) == len(gram) and np.all((c >= 0) & (c < 9)) and
              not np.any((c[i] == c[j]) & edge), ('incorrect coloring', b, code))
        counts['colored_pools'] += 1
        counts['proposed_distance_words'] += len(words(b))
        counts['surviving_nonbasis'] += len(sigs)
        counts['unordered_pool_pairs'] += len(i)
        counts['distance_four_edges'] += int(np.count_nonzero(edge))
        bad = (values != direct) & (values != 2*scale)
        counts['incompatible_pairs'] += int(np.sum(bad))
        if code in HARD or len(gram) == 144:
            rank = fmpz_mat(gram.tolist()).rank()
            # Positive definiteness of T is checked separately by its exact leading minors.
            minors = [int(fmpz_mat(t[:k,:k].tolist()).det()) for k in range(1,b)]
            check(rank == b-1 <= 8 and min(minors) > 0, 'exact rank/PSD factorization')
            first = int(np.flatnonzero(bad)[0]) if np.any(bad) else None
            hist = {str(Fraction(int(v),scale)):int(n) for v,n in zip(*np.unique(values,return_counts=True))}
            if grams is not None:
                grams.append({'code':code,'size':len(gram),'basis_squared_distances':d.tolist(),
                              'barycentric_denominator':den,'barycentric_numerators':coords[
                                  list(range(b))+[idx[w] for w in expected]].tolist(),
                              'candidate_words':expected,'colors':labels,
                              'gram_denominator':scale,'gram_numerators':gram.tolist()})
            if lean_text is not None:
                import re
                tag = 'p'+str(code)
                def capture(pattern):
                    hit=re.search(pattern,lean_text,re.S)
                    check(hit is not None,('Lean certificate missing',tag))
                    return hit.group(1)
                weight=[int(z.strip()) for z in capture('def '+tag+'Weights : Vec := ⟨([^⟩]+)⟩').split(',')]
                common=int(capture('def '+tag+'Den : Int := ([0-9]+)'))
                literal=capture('def '+tag+r' : List Entry := \[(.*?)\]')
                entries=re.findall(r'⟨⟨([^⟩]+)⟩,\s*([0-9]+)⟩',literal)
                vectors=fmpz_mat([[int(z.strip()) for z in row.split(',')] for row,_ in entries])
                diagonal=fmpz_mat([[weight[j] if j==k else 0 for k in range(8)] for j in range(8)])
                check(common>0 and min(weight)>0 and [int(c) for _,c in entries]==labels and
                      scale*(vectors*diagonal*vectors.transpose()) == common*fmpz_mat(gram.tolist()),
                      ('Lean literals differ from independent Gram matrix',tag))
            detailed.append({'code':code,'size':len(gram),'rank':rank,'edges':int(sum(edge)),
                             'color_count':len(set(labels)),'squared_distance_counts':hist,
                             'incompatible_pair':[int(i[first]),int(j[first]),
                               str(Fraction(int(values[first]),scale))] if first is not None else None,
                             'positive_minors':minors})
    check(set(HARD) <= {row['code'] for row in detailed} and
          any(row['size'] == 144 for row in detailed), 'missing highlighted Gram matrices')
    return {'counts':dict(counts),'highlighted':detailed}


def check_root_tree(data):
    binary = list(it.product((0, 1), repeat=3))
    planes = [tuple(i for i, v in enumerate(binary)
                    if sum(x*y for x, y in zip(v, normal)) % 2 == offset)
              for normal in binary[1:] for offset in range(2)]
    # Construct the conventional roots before applying the pairwise change of frame.
    classical = []
    for i, j in it.combinations(range(8), 2):
        for a, b in it.product((-2, 2), repeat=2):
            row = [0]*8
            row[i], row[j] = a, b
            classical.append(row)
    classical.extend(v for v in it.product((-1, 1), repeat=8) if sum(v) % 4 == 0)
    transformed = set()
    for row in classical:
        out = tuple(c//2 for j in range(0,8,2) for c in (row[j]+row[j+1], row[j]-row[j+1]))
        transformed.add(out)

    def serial_key(row):
        supp = tuple(i for i,x in enumerate(row) if x)
        return ((0,supp[0]) if len(supp)==1 else (1,planes.index(supp)),
                tuple(row[i] for i in supp))
    roots = np.array(sorted(transformed, key=serial_key), dtype=np.int64)
    check(len(roots) == 240, 'conventional root count')
    g = roots @ roots.T
    check(np.all(np.diag(g) == 4), 'shell radius')
    for j in range(240):
        reflected = roots - (g[:,j,None]*roots[j])//2
        check(np.all(g[:,j] % 2 == 0) and set(map(tuple,reflected)) == transformed, 'root reflection')
    neg = np.array(list(map(int,data['NEGATIVE_COLORING'])))
    check(len(neg)==240 and np.all((0<=neg)&(neg<9)) and not np.any((g<0)&(neg[:,None]==neg)), 'negative case')
    plane_set = {frozenset(x) for x in planes}
    # Enumerate the entire symmetric group, then test preservation of the 14 planes.
    permutations = [p for p in it.permutations(range(8))
                    if all(frozenset(p[j] for j in q) in plane_set for q in planes)]
    check(len(permutations)==1344, 'coordinate group')
    remaining = {frozenset(t) for j in range(1,9) for t in it.combinations(range(8),j)}
    orbits, splits = [], []
    leaf_count = 0
    for axes, tree in data['ORTHOGONAL_CERTIFICATES'].items():
        orb = {frozenset(p[j] for j in axes) for p in permutations}
        check(orb <= remaining, 'axis orbit overlap')
        remaining -= orb
        current = roots[np.all(roots[:,axes]>=0,axis=1)&np.any(roots[:,axes]>0,axis=1)]
        gram = current @ current.T
        orbits.append([list(axes),len(orb),len(current)])
        group = set()
        if isinstance(tree,list):
            index = {tuple(row):i for i,row in enumerate(current)}
            free = sorted(set(range(8))-set(axes))
            for p in permutations:
                if {p[i] for i in axes} != set(axes):
                    continue
                for signs in it.product((-1,1),repeat=len(free)):
                    sign = np.ones(8,dtype=np.int64)
                    sign[free]=signs
                    action = tuple(index[tuple(x)] for x in current[:,p]*sign)
                    group.add(action)
            for action in group:
                check(tuple(np.argsort(action)) in group and
                      np.array_equal(gram, gram[np.ix_(action,action)]), 'inverse or isometry')

        def walk(node, chosen, actions):
            nonlocal leaf_count
            if isinstance(node,str):
                ids=sorted(chosen)
                labels=np.array(list(map(int,node)))
                check(len(labels)==len(ids) and np.all((0<=labels)&(labels<9)), 'leaf labels')
                check(not np.any((gram[np.ix_(ids,ids)]==0)&(labels[:,None]==labels)), 'orthogonal clash')
                leaf_count+=1
                return
            pivot, absent, present=node
            orbit={p[pivot] for p in actions}
            stabilized={p for p in actions if p[pivot]==pivot}
            check(pivot in chosen and len(actions)==len(orbit)*len(stabilized), 'orbit-stabilizer')
            check(all({p[i] for i in chosen}==chosen for p in actions), 'pool preservation')
            check(all(any(p[q]==pivot for p in actions) for q in orbit), 'return to representative')
            splits.append([list(axes),pivot,len(chosen),len(actions),len(orbit),len(stabilized)])
            walk(absent,chosen-orbit,actions)
            walk(present,{i for i in chosen if gram[i,pivot]>=0},stabilized)
        walk(tree,set(range(len(current))),group)
    check(not remaining and len(splits)==5 and leaf_count==14,'root tree coverage')
    return {'axis_orbits':orbits,'splits':splits,'leaves':leaf_count,
            'root_inner_products':dict(Counter(map(int,g[np.tril_indices(240,-1)])))}


def cap_audit():
    from scipy.optimize import minimize
    # Analytic lower bounds on max_i F_i/s^2 for four exhaustive amplitude regions.
    a, b = Fraction(41,841), Fraction(840,841)
    bounds = [a*(1-Fraction(1,25))-Fraction(1,25),
              (b-(1+a)*Fraction(9,10))/10,
              -Fraction(1,20)+Fraction(99,100)*Fraction(9,10)-Fraction(81,100),
              -Fraction(1,20)+2*Fraction(99,100)*Fraction(81,100)*Fraction(7,10)-1]
    check(min(bounds)>Fraction(1,200),'uniform cap margin')
    centers=np.zeros((9,3),complex)
    for i,k in it.product(range(3),repeat=2):
        centers[3*i+k,i]=21/29
        centers[3*i+k,(i+1)%3]=20*np.exp(2j*np.pi*k/3)/29
    steps=36
    angles=np.arange(steps)*(2*np.pi/(3*steps))
    p,q=np.meshgrid(angles,angles,indexing='ij')
    phase=np.stack([np.ones(p.size),np.exp(1j*p.ravel()),np.exp(1j*q.ravel())],axis=1)
    best=1.
    tested=0
    seeds=[]
    for i in range(49):
        for j in range(49-i):
            amp=np.sqrt(np.array([i,j,48-i-j])/48)
            z=amp*phase
            overlap=np.max(np.abs(z@centers.conj().T)**2,axis=1)
            slot=int(np.argmin(overlap))
            best=min(best,float(overlap[slot]))
            tested+=len(z)
            seeds.append((float(overlap[slot]),amp,p.ravel()[slot],q.ravel()[slot]))
    def value(par):
        t,u,v,w=par
        z=np.array([np.cos(t),np.sin(t)*np.cos(u)*np.exp(1j*v),
                    np.sin(t)*np.sin(u)*np.exp(1j*w)])
        return float(np.max(np.abs(centers.conj()@z)**2))
    seeds.sort(key=lambda row:row[0])
    refined=best
    for _,amp,pa,pb in seeds[:24]:
        x=[np.arccos(amp[0]),np.arctan2(amp[2],amp[1]),pa,pb]
        sol=minimize(value,x,method='Nelder-Mead',options={'maxiter':800,'xatol':1e-12,'fatol':1e-15})
        refined=min(refined,sol.fun)
    check(refined>=601/1200-1e-13,'cap falsification search')
    return {'exact_overlap_lower_bound':'601/1200','case_bounds':[str(v) for v in bounds],
            'grid_vectors':tested,'grid_minimum':best,'local_search_minimum':float(refined)}


def simplex_signs():
    from flint import fmpz_poly as Poly
    from decimal import Decimal, localcontext
    rng=np.random.default_rng(46283)
    var=Poly([0,1])
    shapes=[(a,b) for a in range(10) for b in range(10-a) if a+b]
    def profile(shape):
        a,b=shape
        return [Poly([0])]*(9-a-b)+[var]*a+[Poly([1])]*b
    def sums(v):
        s=sum(v,Poly([]))
        return 6*s,10*(s*s-sum((x*x for x in v),Poly([])))
    def minor_polynomials(m):
        result=[]
        for k in range(1,5):
            total=Poly([])
            for ids in it.combinations(range(4),k):
                for perm in it.permutations(range(k)):
                    part=Poly([(-1)**sum(perm[i]>perm[j] for i,j in it.combinations(range(k),2))])
                    for i,j in enumerate(perm):
                        part*=m[ids[i]][ids[j]]
                    total+=part
            result.append(total)
        return result
    def prove(poly,left,right,depth):
        # Direct homogeneous substitution at the two rays. No interpolation.
        x=Poly([left[0],right[0]])
        y=Poly([left[1],right[1]])
        for k,f in enumerate(poly,start=1):
            transformed=sum((int(c)*x**i*y**(2*k-i) for i,c in enumerate(f.coeffs())),Poly([]))
            if transformed and all(int(c)<=0 for c in transformed.coeffs()):
                return 1,depth
        check(depth<18,'unresolved open cone')
        mid=tuple(a+b for a,b in zip(left,right))
        def at_mid(f,d):
            return sum(int(c)*mid[0]**j*mid[1]**(d-j) for j,c in enumerate(f.coeffs()))
        check(any(at_mid(f,2*k)<0 for k,f in enumerate(poly,1)), 'uncovered subdivision ray')
        a,d=prove(poly,left,mid,depth+1)
        b,e=prove(poly,mid,right,depth+1)
        return a+b,max(d,e)
    leaves=tests=exceptions=depth=0
    for a,b in it.combinations_with_replacement(shapes,2):
        if a in ((5,0),(0,5)) and b in ((5,0),(0,5)):
            exceptions+=1
            continue
        u,v=profile(a),profile(b)
        overlap=u[-1]*v[-1]+sum((x*y for x,y in zip(u[:-1],v[-2::-1])),Poly([]))
        s,f=sums(u)
        t,h=sums(v)
        c1=[[0,-f],[1,s]]
        c2=[[0,-h],[1,t]]
        mat=[[c1[i//2][j//2]*c2[i%2][j%2]-(100*overlap if i==j else 0)
              for j in range(4)] for i in range(4)]
        pp=minor_polynomials(mat)
        n,d=prove(pp,(0,1),(1,1),0)
        leaves+=n
        depth=max(depth,d)
        # Stress the radical inequality itself near both boundary rays and at a random rational.
        with localcontext() as ctx:
            ctx.prec=85
            for ra in (Fraction(1,10**12),Fraction(10**12-1,10**12),
                       Fraction(int(rng.integers(1,10**7)),10**7)):
                x=Decimal(ra.numerator)/Decimal(ra.denominator)
                uv=[[Decimal(0)]*(9-c-e)+[x]*c+[Decimal(1)]*e for c,e in (a,b)]
                def height(vv):
                    sm=sum(vv)
                    return (3*sm-(10*sum(z*z for z in vv)-sm*sm).sqrt())/10
                mp=uv[0][-1]*uv[1][-1]+sum(z*w for z,w in zip(uv[0][:-1],uv[1][-2::-1]))
                check(mp>height(uv[0])*height(uv[1]),'adversarial simplex radical')
                tests+=1
    family=list(it.combinations(range(9),5))
    choices={s:{i for i in s if (i+1)%9 in s} for s in family}
    check(all(choices.values()) and all(not (choices[s]&choices[t]) or len(set(s)&set(t))>=2
          for s,t in it.combinations_with_replacement(family,2)), 'cyclic exception')
    check((leaves,depth,exceptions)==(2445,6,3),'simplex sign census')
    return {'types':len(shapes),'pairs':1485,'exceptional':exceptions,'open_cones':leaves,
            'max_depth':depth,'radical_tests':tests,'special_supports':len(family)}


@lru_cache(maxsize=None)
def signed_square(delta):
    """Prime factorization by trial division, independent of square-divisor search."""
    check(delta >= 0,'negative squared height')
    if not delta:
        return 0,0
    d, sf, root = 2,1,1
    while d*d <= delta:
        power = 0
        while delta % d == 0:
            power += 1
            delta //= d
        root *= d**(power//2)
        if power%2:
            sf *= d
        d += 1
    return sf*delta,root


def anchor_cloud(k):
    """Project using distances to a regular simplex. Store k*u - sum(u) in its
    sum-zero coordinate space. Lengths in this routine are multiplied by 3*k."""
    base = 3*np.eye(k,dtype=np.int64)
    v = np.vstack([np.array(list(it.product(range(3),repeat=k))[1:]),base])
    q = k*v-v.sum(axis=1)[:,None]
    anchors = q[-k:]
    raw = ((q[:,None,:]-anchors[None,:,:])**2).sum(axis=2)
    check(not np.any(raw%k),'projection denominator')
    height = 3*k*(6-2*v) - raw//k
    check(np.all(height==height[:,:1]),'inconsistent height from different anchors')
    good = height[:,0]>=0
    return v[good],q[good],height[good,0]


def direct_anchor_graph(q, height_a, signed_b, sf, pivot_norm, k):
    """Compute squared Euclidean distances directly in the sum-zero plane and
    perpendicular coordinates. Chunk the exact matrix products to bound memory."""
    n=len(q)
    graph=np.zeros((n,n),dtype=bool)
    norm=(q*q).sum(axis=1)
    for start in range(0,n,192):
        sl=slice(start,min(n,start+192))
        flat = norm[sl,None]+norm[None,:]-2*q[sl]@q.T
        check(not np.any(flat%k),'pair projection denominator')
        d=pivot_norm*(flat//k)+(height_a[sl,None]-height_a)**2+sf*(signed_b[sl,None]-signed_b)**2
        graph[sl]=d==18*k*pivot_norm
    return graph


def greedy_numpy(graph):
    n=len(graph)
    # All nine supply colors are kept as ordinary Boolean table columns.
    forbidden=np.zeros((n,9),bool)
    score=graph.sum(axis=1).astype(np.int64)
    colors=np.full(n,-1)
    for _ in range(n):
        v=int(score.argmax())
        options=np.flatnonzero(~forbidden[v])
        check(len(options)>0,'greedy needs a tenth color')
        c=int(options[0])
        colors[v]=c
        score[v]=-1
        affected=(colors<0)&graph[v]&~forbidden[:,c]
        forbidden[affected,c]=True
        score[affected]+=n+1
    return colors


def validate_classes(graph,c):
    c=np.asarray(c)
    check(len(c)==len(graph) and np.all((c>=0)&(c<9)),
          'invalid anchor witness')
    check(not np.any(graph&(c[:,None]==c)),'distance-six pair in one class')


def anchors_audit(data):
    eight={}
    v,q,h=anchor_cloud(8)
    buckets={}
    for i,z in enumerate(h):
        sf,s=signed_square(int(z))
        for sign in ((s,-s) if s else (0,)):
            buckets.setdefault(sf,[]).append((i,sign))
    for sf in sorted(buckets):
        ix,ht=map(np.array,zip(*(buckets[0]+(buckets[sf] if sf else []))))
        graph=direct_anchor_graph(q[ix],np.zeros_like(ht),ht,sf,1,8)
        if sf in data['EIGHT_ANCHOR_COLORS']:
            colors=list(map(int,data['EIGHT_ANCHOR_COLORS'][sf]))
        else:
            colors=[8 if sf==33 and np.all(row==1) else int(row.argmax()) for row in v[ix]]
        validate_classes(graph,colors)
        eight[sf]=len(ix)
    check(len(eight)==9 and max(eight.values())==3872,'eight-anchor census')
    v,q,h=anchor_cloud(7)
    structural=[(int(np.count_nonzero(x)),int(sum(x==2))) for x in v]
    types=sorted({structural[i] for i in np.flatnonzero(h>0)})
    i0=np.flatnonzero(h==0)
    graph=direct_anchor_graph(q[i0],np.zeros(len(i0),dtype=int),np.zeros(len(i0),dtype=int),0,1,7)
    c=greedy_numpy(graph)
    validate_classes(graph,c)
    check(len(c)==42 and len(set(c))==7,'seven-anchor zero-height case')
    stats=Counter()
    largest=0
    for typ in types:
        j,t=typ
        u0=[2]*t+[1]*(j-t)+[0]*(7-j)
        ref=int(np.flatnonzero(np.all(v==u0,axis=1))[0])
        H0=int(h[ref])
        loc=((q-q[ref])**2).sum(axis=1)//7
        layers={0:[]}
        for i in range(len(v)-7):
            if h[i]>0 and structural[i]<typ:
                continue
            for dist in (6,4,2):
                if dist==6 and np.count_nonzero((v[i]==0)&(v[ref]==0))>=6:
                    continue
                twice = int(H0+h[i]+loc[i]-21*dist)
                check(twice%2==0,'height dot nonintegral')
                a=twice//2
                delta=int(h[i])*H0-a*a
                if delta<0:
                    continue
                f,s=signed_square(delta)
                check(f*s*s==delta,'incorrect squarefree decomposition')
                for sign in ((s,-s) if s else (0,)):
                    layers.setdefault(f,[]).append((i,a,sign))
        layers[0].extend((i,0,0) for i in range(len(v)-7,len(v)))
        layers[0].append((ref,H0,0))
        for f in sorted(layers):
            rows=layers[0]+(layers[f] if f else [])
            check(len(set(rows))==len(rows),'duplicate perpendicular record')
            ix,a,b=map(np.array,zip(*rows))
            graph=direct_anchor_graph(q[ix],a,b,f,H0,7)
            hard=typ==(2,2) and f==7
            c=list(map(int,data['SEVEN_ANCHOR_HARD'])) if hard else greedy_numpy(graph)
            validate_classes(graph,c)
            if hard:
                check(len(c)==1651,'hard anchor length')
            stats['hard' if hard else str(len(set(c)))]+=1
            stats['positions']+=len(rows)
            stats['pools']+=1
            largest=max(largest,len(rows))
    check(len(types)==20 and stats=={'7':249,'8':5,'9':7,'hard':1,'positions':58467,'pools':262}
          and largest==2213,'seven-anchor census')
    return {'eight_anchor_pools':eight,'seven_anchor_types':len(types),'planar':42,
            'seven_anchor_census':dict(stats),'largest':largest}


def other_finite_checks(data):
    from scipy.optimize import milp, Bounds, LinearConstraint
    pts=np.array(data['PARTITION_POINTS'],dtype=np.int64)
    d=((pts[:,None,:]-pts[None,:,:])**2).sum(axis=2)
    B=857606308611
    total=1000001796601
    check(int(d.max())==total and fmpz_mat((pts[1:]-pts[0]).tolist()).rank()==8,'28-point rank')
    row,col=np.tril_indices(len(pts),-1)
    check(list(zip(row[d[row,col]==total],col[d[row,col]==total]))==[(6,1)] and
          list(zip(row[d[row,col]==B],col[d[row,col]==B]))==[(18,3)],'unique distance thresholds')
    short=ig.Graph(len(pts),[(int(i),int(j)) for i,j in zip(row,col) if d[i,j]<B])
    classes=[frozenset(x) for x in short.maximal_cliques()]
    check(Counter(map(len,classes))=={3:43,4:7},'28-point independence classes')
    # Decide covers by branching on the classes containing an uncovered vertex:
    # overlapping chosen classes can always be trimmed to a partition.
    universe=frozenset(range(len(pts)))
    @lru_cache(maxsize=None)
    def can_cover(left,slots):
        if len(left)<=slots:
            return True
        if not slots:
            return False
        parts={c&left for c in classes if c&left}
        if slots*max(map(len,parts))<len(left):
            return False
        v=min(left,key=lambda j:sum(j in c for c in parts))
        return any(can_cover(left-c,slots-1) for c in parts if v in c)
    check(not can_cover(universe,9),'spurious nine-cover')
    part=data['PARTITION_UPPER']
    check(sorted(it.chain.from_iterable(part))==list(range(28)) and
          max(d[i,j] for s in part for i,j in it.combinations(s,2))==B,'upper cover')
    # Independent numerical optimization is diagnostic. The backtracking above is exact.
    mat=np.array([[int(i in c) for c in classes] for i in range(len(pts))])
    sol=milp(np.ones(len(classes)),bounds=Bounds(0,1),integrality=np.ones(len(classes)),
             constraints=LinearConstraint(mat,1,np.inf))
    check(sol.success and abs(sol.fun-10)<1e-7,'integer optimization comparison')
    return {'points':28,'pairs':378,'rank':8,'bottleneck_squared':B,'diameter_squared':total,
            'maximal_short_classes':len(classes),'exact_cover_9':False,'MILP_minimum':round(sol.fun)}


def supporting_checks(geng):
    import sympy as sy
    # Primitive SRG sieve: enumerate both integer multiplicities and use the
    # characteristic polynomial and the unsquared sign in the trace equation.
    srg=[]
    for n in range(10,45):
        for k in range(9,n-1):
            for lam in range(k-1):
                for mu in range(1,k):
                    if k*(k-lam-1)!=(n-k-1)*mu:
                        continue
                    a=lam-mu
                    disc=a*a+4*(k-mu)
                    for ms in range(1,9):
                        m=n-1-2*ms
                        rhs=-2*k-(n-1)*a
                        if rhs*m>=0 and rhs*rhs==m*m*disc:
                            srg.append([n,k,lam,mu,ms])
    check(len(srg)==7,'independent SRG parameter census')
    cubic=[0,0]
    for line in subprocess.run([geng,'-q','-d3','-D3','8'],check=True,capture_output=True).stdout.splitlines():
        digits=''.join(format(c-63,'06b') for c in line[1:])[:28]
        graph=as_graph(distance_table(8,digits),2)
        multi=math.factorial(8)//graph.count_automorphisms()
        cubic[0]+=multi
        ns=[set(graph.neighbors(i)) for i in range(8)]
        if all(j in ns[i] or len(ns[i]&ns[j])<=1 for i,j in pairs(8)):
            check(sorted(graph.connected_components().sizes())==[4,4],'cubic exception')
            cubic[1]+=multi
    check(cubic==[19355,35],'cubic census')

    # Every punctured qualifying [8,4] code is a [7,4,3] Hamming code.
    # Obtain all labeled Hamming codes by relabeling parity-check columns.
    cols=np.array(list(it.product(range(2),repeat=3))[1:],dtype=int)
    words7=np.array(list(it.product(range(2),repeat=7)),dtype=int)
    codes=set()
    for perm in it.permutations(range(7)):
        c=np.flatnonzero(np.all((words7@cols[list(perm)])%2==0,axis=1))
        codes.add(tuple(map(int,c)))
    check(len(codes)==30,'labeled punctured code census')
    restored=0
    for c in codes:
        cw=words7[list(c)]
        # All linear functionals on C arise by restricting a dot product on F2^7.
        extra=np.unique((cw@words7.T%2).T,axis=0)
        check(len(extra)==16,'possible last coordinates')
        for column in extra:
            if min((cw.sum(axis=1)+column)[1:])>=4:
                check(column[-1] and np.all(cw[-1]==1),'missing full support')
                restored+=1
    check(restored==30,'extended Hamming codes')
    def gauss(n,k,q):
        return math.prod(q**n-q**i for i in range(k))//math.prod(q**k-q**i for i in range(k))
    check(gauss(8,4,2)==200787 and sum(gauss(4,k,3) for k in range(5))==212,'linear code counts')
    cube=np.array(list(it.product(range(2),repeat=8)))
    hamming=np.count_nonzero(cube[:,None,:]!=cube[None,:,:],axis=2)
    signed=2*cube-1
    odd=cube.sum(axis=1)%2==1
    signed[odd,0]*=-1
    check(np.all(np.prod(signed,axis=1)==1),'cube to even-sign root')
    same=odd[:,None]==odd
    check(np.all((hamming%2==0)==same) and np.array_equal(
          ((signed[:,None,:]-signed[None,:,:])**2).sum(axis=2)[same],4*hamming[same]),'cube parity')
    # The 124-point example is checked separately with floating-point coordinates.
    T,t,U,V=sy.symbols('T t U V')
    la=(T+t-1)/(T+t*(t-1))
    mu=t*(t-1)/(T+t*(t-1))
    x=la+mu-1
    check(sy.cancel(la*mu-x-T*x**2)==0,'edge parameterization')
    norm=lambda u:T+(2*T-1)*u
    check(sy.expand(norm(U)+norm(V)-(2*T-1)*(1+U)*(1+V)-1-(1-2*T)*U*V)==0,
          'cross-edge distance identity')
    # Gram rank and characteristic spectrum of the centered 15-point seed.
    side=(3-sy.sqrt(5))/2
    near=np.empty((15,15),dtype=object)
    for i,j in it.product(range(15),repeat=2):
        near[i,j]=0 if i==j else side if i//5==j//5 and (i-j)%5 in (1,4) else 1
    r=sy.Rational(1,2)-sy.sqrt(5)/30
    G=sy.Matrix(15,15,lambda i,j:r-near[i,j]/sy.Integer(2))
    check(G.rank()==8,'pentagon exact rank')
    # Re-evaluate the 124-point geometry from trigonometric coordinates;
    # classification at ties is justified by the algebra in the article.
    N=31
    theta=np.pi/62
    a=1/(4*np.cos(theta)**2)
    radius=np.sqrt(1-2*a)/np.sqrt(3)
    T0=(1+a)/3
    s=(1-4*np.sin(theta)**2)**2
    K=np.sqrt((1-s)/(1-2*T0))
    t=1+T0*K/(1-K)
    la0=(T0+t-1)/(T0+t*(t-1))
    mu0=t*(t-1)/(T0+t*(t-1))
    p=np.zeros((124,8))
    for g,i in it.product(range(3),range(N)):
        p[N*g+i,2*g:2*g+2]=np.sqrt(a)*np.array([np.cos(2*np.pi*i/N),np.sin(2*np.pi*i/N)])
        p[N*g+i,6:]=radius*np.array([np.cos(2*np.pi*g/3),np.sin(2*np.pi*g/3)])
    for i in range(N):
        p[93+i]=la0*p[14*i%31]+mu0*p[31+15*i%31]
    dd=((p[:,None,:]-p[None,:,:])**2).sum(axis=2)
    ii,jj=np.tril_indices(124,-1)
    adj=np.abs(dd[ii,jj]-1)<1e-11
    counts=[int(np.sum(adj&(ii<93))),int(np.sum(adj&(ii>=93)&(jj<93))),
            int(np.sum(adj&(jj>=93)))]
    check(counts==[2976,1085,31] and dd.max()<1+1e-12,'31-gon coordinate stress')
    # Exact weighted determinant and the finite integral size constraints.
    w=sy.symbols('w:5')
    mat=sy.zeros(5)
    for i in range(5):
        mat[i,(i+1)%5]=mat[(i+1)%5,i]=w[i]
    check(sy.expand(mat.det()-2*math.prod(w))==0 and
          sy.expand(mat[:4,:4].det()-(w[0]*w[2])**2)==0,'cycle minors')
    sizes=0
    for m in it.product(range(1,10),repeat=5):
        if sum(m)!=19 or any(m[i]+m[(i+1)%5]>9 for i in range(5)):
            continue
        l=[9-m[(i+3)%5]-m[(i+4)%5] for i in range(5)]
        check(sum(l)==7 and all(m[i]-l[i]-l[i-2]==1 for i in range(5)),'shared dimensions')
        sizes+=1
    check(sizes==330,'cycle size patterns')
    return {'srg_rows':srg,'cubic_labeled':cubic,'cube_pairs':32640,'binary_codes':200787,
            'eligible_binary_codes':restored,'ternary_codes':212,'pentagon_rank':8,
            '31gon_numeric_contact_counts':counts,'five_clique_size_patterns':sizes}


def small_critical_graphs(geng):
    """Exact chromatic recursion on all graphs through seven vertices, including K1."""
    counts=Counter()
    for n in range(1,8):
        lines=subprocess.run([geng,'-q',str(n)],check=True,capture_output=True).stdout.splitlines()
        for line in lines:
            digits=''.join(format(c-63,'06b') for c in line[1:])[:n*(n-1)//2]
            graph=as_graph(distance_table(n,digits),2)
            classes=list(map(frozenset,graph.complementer(loops=False).maximal_cliques()))
            @lru_cache(maxsize=None)
            def chi(vertices):
                if not vertices:
                    return 0
                v=min(vertices)
                return 1+min(chi(vertices-part) for part in classes if v in part)
            vertices=frozenset(range(n))
            k=chi(vertices)
            if all(chi(vertices-{v})<k for v in vertices):
                counts[str(k)]+=1
                check(not graph.complementer(loops=False).is_connected() or n>=2*k-1,
                      'small critical graph breaks Gallai')
                if n>1:
                    check(min(graph.degree())>=k-1,'critical minimum degree')
            counts['graphs']+=1
    return dict(counts)


def negative_controls(records):
    from copy import deepcopy
    row=next(r for r in records if r[1]==HARD[1])
    d=from_code(row[0],row[1])
    def reject(r,reason):
        try:
            pool_audit([r])
        except ValueError as ex:
            check(reason in str(ex),('wrong reason for rejecting changed data',str(ex)))
        else:
            raise ValueError('accepted corrupted witness')
    r=deepcopy(row)
    r[2][0].pop()
    reject(r,'missing or extra point')
    r=deepcopy(row)
    i,j=next((i,j) for i,j in pairs(row[0]) if d[i,j]==4)
    r[2][1][i]=r[2][1][j]
    reject(r,'incorrect coloring')
    r=deepcopy(row)
    r[2][2]=r[2][2].replace('1', '0', 1)
    reject(r,'reference diameter edge set differs')
    r=deepcopy(row)
    r[2][1][0]=0.5
    reject(r,'noninteger color')
    return ['removed distance word','merged colors on a known distance-four edge',
            'removed an exported distance-four edge','noninteger color label']


def revision_five(data):
    from scipy.optimize import linprog
    from collections import deque
    base=np.array(data['PARTITION_POINTS'],dtype=np.int64)
    sq=((base[:,None,:]-base[None,:,:])**2).sum(axis=2)
    edges=tuple((i,j) for i,j in it.combinations(range(28),2) if sq[i,j]>=857606308611)
    graph=ig.Graph(28,edges)
    classes=graph.complementer(loops=False).maximal_cliques()
    matrix=np.array([[int(i in cls) for cls in classes] for i in range(28)])
    lp=linprog(np.ones(len(classes)),A_ub=-matrix,b_ub=-np.ones(28),method='highs')
    check(lp.success,'fractional coloring proposal')
    primal=[Fraction(float(t)).limit_denominator(100000) for t in lp.x]
    dual=[Fraction(float(-t)).limit_denominator(100000) for t in lp.ineqlin.marginals]
    check(min(primal+dual)>=0 and sum(primal)==sum(dual)==Fraction(121,14) and
          all(sum(w for c,w in zip(classes,primal) if v in c)>=1 for v in range(28)) and
          all(sum(dual[v] for v in c)<=1 for c in classes),'fractional primal/dual gap')

    terminals=Counter()
    @lru_cache(maxsize=None)
    def contract_proof(n,links):
        host=ig.Graph(n,links)
        large=host.maximal_cliques(min=8)
        if any(len(c)>=10 for c in large):
            terminals['ten_clique']+=1
            return
        rules=[]
        def moves(vertices,candidates):
            return tuple((v,a) for v in sorted(set(vertices)) for a in sorted(candidates[v]))
        def build_candidates(c):
            return {v:set(c)-set(host.neighbors(v)) for v in range(n) if v not in c}
        for c in large:
            if len(c)!=9:
                continue
            lists=build_candidates(c)
            for v in lists:
                if len(lists[v])<=1:
                    rules.append(moves([v],lists))
            for v,w in it.combinations(lists,2):
                if lists[v].isdisjoint(lists[w]):
                    rules.append(moves([v,w],lists))
        if not rules or min(map(len,rules))>2:
            for c in large:
                if len(c)!=8:
                    continue
                lists=build_candidates(c)
                single={v for v in lists if len(lists[v])==1}
                adj={v:sorted(w for w in host.neighbors(v)
                              if w in lists and lists[v].isdisjoint(lists[w])) for v in lists}
                for v in sorted(single):
                    todo=deque([((v,0),[v])])
                    seen={(v,0)}
                    while todo:
                        (last,parity),walk=todo.popleft()
                        if last in single and parity==1:
                            rules.append(moves(walk,lists))
                            continue
                        for w in adj[last]:
                            key=(w,1-parity)
                            if key not in seen:
                                seen.add(key)
                                todo.append((key,walk+[w]))
        check(rules,('unresolved contraction',n))
        required=min(rules,key=lambda s:(len(s),s))
        if not required:
            terminals['empty_required_identifications']+=1
        for v,a in required:
            check(not host.are_adjacent(v,a),'contracted an edge')
            # Relabel explicitly and reconstruct the entire image edge set.
            image={j:i for i,j in enumerate(w for w in range(n) if w!=v)}
            image[v]=image[a]
            projected=tuple(sorted({tuple(sorted((image[i],image[j]))) for i,j in links}))
            check(all(i<j for i,j in projected),'loop after quotient')
            contract_proof(n-1,projected)
    contract_proof(28,edges)
    matr=[list(map(int,format(r,'028b')[::-1])) for r in data['SPARSE_TARGET_ROWS']]
    A=np.array(matr)
    check(A.shape==(28,28) and np.array_equal(A,A.T) and not np.any(np.diag(A)),'sparse adjacency')
    sparse=[(i,j) for i,j in it.combinations(range(28),2) if A[i,j]]
    H=ig.Graph(28,sparse)
    check(len(sparse)==234 and set(sparse)<=set(edges),'sparse target not subgraph')
    cliques=H.largest_cliques()
    check(len(cliques)==4 and len(cliques[0])==7,'sparse cliques')
    fixed=cliques[0]
    colors={p:i for i,p in enumerate(fixed)}
    neighbors=list(map(set,H.get_adjlist()))
    nodes=0
    def extend():
        nonlocal nodes
        nodes+=1
        if len(colors)==28:
            return True
        allowed={}
        largest=min(8,max(colors.values())+1)
        for x in range(28):
            if x not in colors:
                allowed[x]=set(range(largest+1))-{colors[y] for y in neighbors[x] if y in colors}
        x=min(allowed,key=lambda v:(len(allowed[v]),-len(neighbors[v]),v))
        for c in sorted(allowed[x]):
            colors[x]=c
            if extend():
                return True
            del colors[x]
        return False
    check(not extend(),'sparse graph unexpectedly nine-colorable')
    certs=data['SPARSE_DELETION_COLORINGS'].split()
    check(len(certs)==234,'edge deletion count')
    for edge,labels in zip(sparse,certs,strict=True):
        check(len(labels)==28 and set(labels)<=set('012345678') and
              [e for e in sparse if labels[e[0]]==labels[e[1]]]==[edge], 'edge deletion witness')
    pts=np.array(data['REFINED_POINTS'],dtype=np.int64)
    D=((pts[:,None,:]-pts[None,:,:])**2).sum(axis=2)
    low,hi=min(int(D[i,j]) for i,j in sparse),int(D.max())
    part=data['REFINED_PARTITION']
    check((low,hi)==(8576825376162369,10000000189461839) and
          fmpz_mat((pts[1:]-pts[0]).tolist()).rank()==8 and
          [(i,j) for i,j in it.combinations(range(28),2) if D[i,j]==hi]==[(0,11)] and
          sorted(it.chain.from_iterable(part))==list(range(28)) and len(part)==9 and
          max(D[i,j] for group in part for i,j in it.combinations(group,2))==low,
          'refined exact embedding')
    return {'fractional_chromatic':'121/14','required_edges':len(edges),
            'contraction_states':contract_proof.cache_info().currsize,'terminal_states':dict(terminals),
            'sparse_edges':len(sparse),'clique_number':7,'maximum_cliques':4,'nine_color_search_states':nodes,
            'edge_deletions':len(certs),'refined_bottleneck_squared':low,'refined_diameter_squared':hi}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=Path,default=Path(__file__).with_name('verify_borsuk_r8.py'))
    parser.add_argument('--witnesses',type=Path,default=Path('witnesses.json'))
    parser.add_argument('--geng',default=shutil.which('geng') or shutil.which('nauty-geng') or 'geng')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--grams',type=Path,help='write the five exact Gram matrices and color labels')
    parser.add_argument('--lean',type=Path,default=Path(__file__).with_name('BorsukAudit.lean'))
    args=parser.parse_args()
    data=literals(args.reference)
    raw=args.witnesses.read_bytes()
    records=json.loads(raw)
    import flint, scipy, sympy, sys
    results={'reference_sha256':hashlib.sha256(args.reference.read_bytes()).hexdigest(),
             'witness_sha256':hashlib.sha256(raw).hexdigest(),
             'versions':{'python':sys.version.split()[0],'numpy':np.__version__,'igraph':ig.__version__,
                         'python-flint':flint.__version__,'scipy':scipy.__version__,'sympy':sympy.__version__}}
    matching_lean=args.lean.read_text()
    grams=[] if args.grams else None
    jobs=[('bases',lambda:independent_basis_census(args.geng,records)),
          ('pools',lambda:pool_audit(records,grams,matching_lean)),('roots',lambda:check_root_tree(data)),
          ('caps',cap_audit),('simplex',simplex_signs),('anchors',lambda:anchors_audit(data)),
          ('quantitative',lambda:other_finite_checks(data)),('supporting',lambda:supporting_checks(args.geng)),
          ('small_critical',lambda:small_critical_graphs(args.geng)),('revision_five',lambda:revision_five(data)),
          ('negative_controls',lambda:negative_controls(records))]
    for title,run in jobs:
        results[title]=run()
        print(title,'passed',flush=True)
    results['lean_gram_matrices_matched']=5
    if args.grams:
        args.grams.write_text(json.dumps(grams,separators=(',',':'))+'\n')
    serialized=json.dumps(results,indent=2)+'\n'
    if args.output:
        args.output.write_text(serialized)
    else:
        print(serialized,end='')


if __name__=='__main__':
    main()
