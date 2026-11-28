# LP check of the fifteen-cube lifting. Uses only the 14 score lists and heights
# from cube15_certificate.json (not its masses). Coordinates: labels j = 1..15 (nonzero F_2^4), bit j-1 of v.
import json, sys, time
import numpy as np
from scipy.optimize import linprog

t0 = time.time()
cert = json.load(open(sys.argv[1]))
n = 15; N = 1 << n
key = {tuple(s): hgt for s, hgt in zip(cert["scores"], cert["height"])}
assert len(key) == 14
dot = lambda a, j: bin(a & j).count("1") & 1
def scores(v):
    f = [1] + [1 - 2 * ((v >> (j - 1)) & 1) for j in range(1, 16)]
    return tuple(sorted(sum(f[j] * (1 - 2 * dot(a, j)) for j in range(16)) for a in range(16)))
h = np.zeros(N)
seen = set()
for v in range(N):
    s = scores(v); seen.add(s); h[v] = key[s]
assert seen == set(key)
zeros = sorted(v for v in range(N) if h[v] == 0)
chars = sorted(sum(dot(a, j) << (j - 1) for j in range(1, 16)) for a in range(16))
assert zeros == chars, (len(zeros))
print("heights built, zero set = 16 characters", round(time.time() - t0, 1), "s")

def perm_from_label_map(L):
    return [L(j) - 1 for j in range(1, 16)]  # bit j-1 -> bit L(j)-1
rot = perm_from_label_map(lambda j: ((j << 1) | (j >> 3)) & 15)
tv = perm_from_label_map(lambda j: j ^ ((j & 1) << 1))
def pm(x, p):
    y = 0
    for j in range(n):
        if (x >> j) & 1: y |= 1 << p[j]
    return y
for p in (rot, tv):
    assert sorted(p) == list(range(n))
    assert all(h[pm(v, p)] == h[v] for v in range(N))
r1 = chars[1]
assert all(h[v ^ r1] == h[v] for v in range(N))
print("symmetries preserve h")
pc = lambda x: bin(x).count("1")
def images(M, f):
    yield pm(M, rot), pm(f, rot)
    yield pm(M, tv), pm(f, tv)
    yield M, f ^ (r1 & M)
done = set(); reps = []
total = 0
for M in range(N):
    if pc(M) > 6: continue
    f = M
    while True:
        total += 1
        if (M, f) not in done:
            orb = {(M, f)}; st = [(M, f)]
            while st:
                a, b = st.pop()
                for q in images(a, b):
                    if q not in orb: orb.add(q); st.append(q)
            done |= orb; reps.append(((M, f), len(orb)))
        if f == 0: break
        f = (f - 1) & M
assert sum(k for _, k in reps) == total == len(done)
print("faces", total, "orbits", len(reps), round(time.time() - t0, 1), "s")
mingap = 1e18; worst = None
for (M, f), k in reps:
    D = (N - 1) ^ M
    free = [j for j in range(n) if (D >> j) & 1]
    corners = []; sub = D
    while True:
        corners.append(f | sub)
        if sub == 0: break
        sub = (sub - 1) & D
    corners = np.array(corners)
    A = np.vstack([np.ones(len(corners))] + [((corners >> j) & 1).astype(float) for j in free])
    bvec = np.array([1.0] + [0.5] * len(free))
    res = linprog(h[corners], A_eq=A, b_eq=bvec, bounds=(0, None), method="highs")
    assert res.status == 0
    pair = min((h[c] + h[c ^ D]) / 2 for c in corners)
    g = pair - res.fun
    if g < mingap: mingap = g; worst = (M, f, k, res.fun, pair)
print("min gap", mingap, "worst", worst, round(time.time() - t0, 1), "s")
print("PASS" if mingap > 2 else "FAIL")
