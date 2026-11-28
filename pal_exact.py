# Exact (Fraction) check of the printed midpoint certificates, n=11 (ten table rows) and n=15 (35 JSON faces).
import sys, json, re
from fractions import Fraction as Fr

pc = lambda x: bin(x).count("1")
def pm(x, p):
    y = 0
    for j in range(len(p)):
        if (x >> j) & 1: y |= 1 << p[j]
    return y

def check_face(n, h, M, f, mass, need):
    """mass: dict corner->int. Returns (witness mean, cheapest opposite-pair mean, gap)."""
    N = 1 << n; D = (N - 1) ^ M
    assert all(c & M == f for c in mass), "support leaves face"
    tot = sum(mass.values()); assert tot > 0 and all(a > 0 for a in mass.values())
    for j in range(n):
        if (D >> j) & 1:
            assert 2 * sum(a for c, a in mass.items() if (c >> j) & 1) == tot, "bit %d not balanced" % j
    wit = Fr(sum(a * h[c] for c, a in mass.items()), tot)
    pair = None; sub = D
    while True:
        c = f | sub
        v = Fr(h[c] + h[c ^ D], 2)
        if pair is None or v < pair: pair = v
        if sub == 0: break
        sub = (sub - 1) & D
    assert pair - wit >= need, (M, f, wit, pair)
    return wit, pair, pair - wit

def closure(rep, gens, nbits):
    M0, f0 = rep[0]; orb = {(M0, f0): rep[1]}; st = [(M0, f0)]
    while st:
        M, f = st.pop(); mass = orb[(M, f)]
        for kind, g in gens:
            if kind == "perm":
                q = (pm(M, g), pm(f, g)); m2 = {pm(c, g): a for c, a in mass.items()}
            else:  # xor flip
                q = (M, f ^ (g & M)); m2 = {c ^ g: a for c, a in mass.items()}
            if q not in orb:
                orb[q] = m2; st.append(q)
    return orb

# ---------------- n = 11 ----------------
n = 11; N = 1 << n
sq = {(j * j) % n for j in range(1, n)}
R = [0] + [sum(1 << j for j in range(n) if j == i or ((i - j) % n) in sq) for i in range(n)]
tab = {-55: 0, -25: 12, -9: 12, -7: 8, 7: 12, 9: 12, 25: 12, 55: 3}
h = [tab[-sum((n - 2 * pc(u ^ v)) ** 3 for u in R) // 24] for v in range(N)]
p3 = [10, 9, 7, 3, 4, 5, 8, 2, 6, 1, 0]
gens = [("perm", [(j + 1) % n for j in range(n)]), ("perm", [(3 * j) % n for j in range(n)])]
# third generator: permutation then xor 1477, applied as a single isometry
def g3(x): return pm(x, p3) ^ 1477
assert sorted(g3(r) for r in R) == sorted(R), "third generator does not fix R"
assert all(h[g3(v)] == h[v] for v in range(N))
for _, p in gens:
    assert sorted(pm(r, p) for r in R) == sorted(R)
# Table 1 is read from the paper's own main.tex (argv[1]), so the check is of the printed table.
tex = open(sys.argv[1], encoding="utf8").read()
blk = tex[tex.index(r"\begin{tabular}{rrlrr}"):tex.index(r"\label{tab:eleven}")]
rows = []
for line in blk.splitlines():
    m = re.match(r"^\$(\d+),(\d+)\$ & \$(\d+)\$ & (.+?) & \$([-\d/]+)\$ & \$([-\d/]+)\$(\\\\)?$", line.strip())
    if not m:
        continue
    sup = m.group(4).strip()
    if sup == r"all of $R$":
        sup = "All of R"
    else:
        assert sup.startswith("$") and sup.endswith("$"), sup
        sup = sup[1:-1].replace("{:}", ":")
    rows.append((m.group(1), m.group(2), m.group(3), sup, m.group(5), m.group(6)))
assert len(rows) == 10, len(rows)
allfaces = set(); total = 0; mingap = None
for Ms, fs, sz, sup, wcol, pcol in rows:
    M, f = int(Ms), int(fs)
    if sup.strip().startswith("All of R"):
        mass = {r: 1 for r in R}
    else:
        mass = {}
        for tok in sup.split(","):
            tok = tok.strip(); c, _, a = tok.partition(":"); mass[int(c)] = int(a) if a else 1
    # orbit under the three generators (third = perm then flip, as one map on faces)
    orb = {(M, f): mass}; st = [(M, f)]
    while st:
        a, b = st.pop(); ms = orb[(a, b)]
        imgs = [((pm(a, p), pm(b, p)), {pm(c, p): w for c, w in ms.items()}) for _, p in gens]
        P3M = pm(a, p3); imgs.append(((P3M, pm(b, p3) ^ (1477 & P3M)), {g3(c): w for c, w in ms.items()}))
        for q, m2 in imgs:
            if q not in orb: orb[q] = m2; st.append(q)
    assert len(orb) == int(sz), (M, f, len(orb), sz)
    assert not (allfaces & set(orb)); allfaces |= set(orb); total += len(orb)
    w0, p0, g0 = check_face(n, h, M, f, mass, 1)
    assert w0 == Fr(wcol.strip()) and p0 == Fr(pcol.strip()), (M, f, w0, p0, wcol, pcol)
    for (a, b), ms in orb.items():
        w, p_, g = check_face(n, h, a, b, ms, 1)
        mingap = g if mingap is None or g < mingap else mingap
expect = sum(1 for M in range(N) if n - pc(M) >= 7 for _ in range(1 << pc(M)))
assert total == expect == 6843, (total, expect)
print("n=11: 10 rows, Witness/Pair columns match, orbits disjoint with printed sizes, total", total, "faces, exact min gap", mingap)

# ---------------- n = 15 ----------------
cert = json.load(open(sys.argv[2]))
n = 15; N = 1 << n
dot = lambda a, j: pc(a & j) & 1
key = {tuple(s): t for s, t in zip(cert["scores"], cert["height"])}
def sc(v):
    fv = [1] + [1 - 2 * ((v >> (j - 1)) & 1) for j in range(1, 16)]
    return tuple(sorted(sum(fv[j] * (1 - 2 * dot(a, j)) for j in range(16)) for a in range(16)))
h = [key[sc(v)] for v in range(N)]
rot = [(((j + 1) << 1 | (j + 1) >> 3) & 15) - 1 for j in range(15)]
tv = [((j + 1) ^ (((j + 1) & 1) << 1)) - 1 for j in range(15)]
r1 = sum(dot(1, j) << (j - 1) for j in range(1, 16))
for p in (rot, tv): assert all(h[pm(v, p)] == h[v] for v in range(N))
assert all(h[v ^ r1] == h[v] for v in range(N))
certfaces = {(F["mask"], F["value"]): {c: a for c, a in F["mass"]} for F in cert["faces"]}
assert len(certfaces) == 35
mingap = None; seen = set(); total = 0
for (M, f), mass in certfaces.items():
    w, p_, g = check_face(n, h, M, f, mass, 3)  # perturbation < 1 needs gap > 2
    mingap = g if mingap is None or g < mingap else mingap
    orb = {(M, f)}; st = [(M, f)]
    while st:
        a, b = st.pop()
        for q in ((pm(a, rot), pm(b, rot)), (pm(a, tv), pm(b, tv)), (a, b ^ (r1 & a))):
            if q not in orb: orb.add(q); st.append(q)
    assert len(orb & set(certfaces)) == 1, "orbit holds more than one certificate face"
    assert not (seen & orb); seen |= orb; total += len(orb)
expect = sum(1 << pc(M) for M in range(N) if pc(M) <= 6)
assert total == expect == 442347, (total, expect)
print("n=15: 35 certificate faces exact, one per orbit, orbits cover all", total, "faces, exact min gap", mingap)
