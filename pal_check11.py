# Check of the eleven-cube lifting by linear programming; does not read the certificates.
# For each coordinate face F with >= 7 free coordinates: LP min of mean height over distributions on the
# corners of F with mean equal to the centre of F; compare with the cheapest opposite pair of F.
# Gap > 0 for every face  =>  no pair at distance >= 7 lies on a common lower face (regular subdivision).
import itertools, sys
import numpy as np
from scipy.optimize import linprog

n = 11
N = 1 << n
sq = {(j * j) % n for j in range(1, n)}
R = [0]
for i in range(n):
    m = 0
    for j in range(n):
        if j == i or ((i - j) % n) in sq:
            m |= 1 << j
    R.append(m)
assert len(set(R)) == 12
pc = lambda x: bin(x).count("1")
for a, b in itertools.combinations(R, 2):
    assert pc(a ^ b) == 6
# sign rows + ones column orthogonal
S = np.array([[1] + [1 - 2 * ((r >> j) & 1) for j in range(n)] for r in R])
assert (S @ S.T == 12 * np.eye(12)).all()
C24 = [-sum((n - 2 * pc(u ^ v)) ** 3 for u in R) for v in range(N)]  # 24*C(v)
assert all(c % 24 == 0 for c in C24)
C = [c // 24 for c in C24]
tab = {-55: 0, -25: 12, -9: 12, -7: 8, 7: 12, 9: 12, 25: 12, 55: 3}
assert set(C) == set(tab), sorted(set(C))
h = np.array([tab[c] for c in C], dtype=float)
assert sorted(v for v in range(N) if h[v] == 0) == sorted(R)
print("C values", sorted(set(C)), "counts", {c: C.count(c) for c in sorted(set(C))})

# symmetry: shift i->i+1 and multiplier i->3i preserve R (checked), so h is invariant
def perm_mask(x, p):
    y = 0
    for j in range(n):
        if (x >> j) & 1:
            y |= 1 << p[j]
    return y
gens = [[(j + 1) % n for j in range(n)], [(3 * j) % n for j in range(n)]]
for p in gens:
    assert sorted(perm_mask(r, p) for r in R) == sorted(R)
    assert all(h[perm_mask(v, p)] == h[v] for v in range(N))

full = len(sys.argv) > 1 and sys.argv[1] == "full"
faces = []
for M in range(N):
    if n - pc(M) < 7:
        continue
    f = M
    while True:  # all f subset of M
        faces.append((M, f))
        if f == 0:
            break
        f = (f - 1) & M
print("faces with >=7 free coords", len(faces))
if not full:
    seen = set(); reps = []
    for (M, f) in faces:
        if (M, f) in seen:
            continue
        orb = {(M, f)}; stack = [(M, f)]
        while stack:
            a, b = stack.pop()
            for p in gens:
                q = (perm_mask(a, p), perm_mask(b, p))
                if q not in orb:
                    orb.add(q); stack.append(q)
        seen |= orb
        reps.append(((M, f), len(orb)))
    assert sum(k for _, k in reps) == len(faces)
    work = reps
else:
    work = [(F, 1) for F in faces]
print("faces to solve", len(work))
mingap = 1e9; worst = None
for (M, f), k in work:
    D = (N - 1) ^ M
    free = [j for j in range(n) if (D >> j) & 1]
    corners = []
    sub = D
    while True:
        corners.append(f | sub)
        if sub == 0:
            break
        sub = (sub - 1) & D
    A = np.array([[1.0] * len(corners)] + [[float((c >> j) & 1) for c in corners] for j in free])
    bvec = np.array([1.0] + [0.5] * len(free))
    cost = np.array([h[c] for c in corners])
    res = linprog(cost, A_eq=A, b_eq=bvec, bounds=(0, None), method="highs")
    assert res.status == 0
    pair = min((h[c] + h[c ^ D]) / 2 for c in corners)
    gap = pair - res.fun
    if gap < mingap:
        mingap = gap; worst = (M, f, res.fun, pair)
print("min gap (pair mean - LP witness mean) =", round(mingap, 9), "at face M,f,witness,pair", worst)
print("PASS" if mingap > 0.5 else "FAIL")
