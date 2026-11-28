# LP check of the n=3 and n=7 parity-test liftings.
# n=7: coordinates = nonzero vectors of F_2^3 in integer order 1..7; rows c0 = all ones, c1,c2,c3 = the label bits;
# h(x) = 27 chi0 + 9 chi1 + 3 chi2 + chi3, chi_j = (-1)^(c_j . x).  n=3: h = chi0 (parity).
# For every face with >= T+1 free coordinates: LP min mean height over distributions centred at the face centre,
# compared with the cheapest opposite pair; need gap > 2*eps for a perturbation of size eps (both use eps = 1/4).
import sys
import numpy as np
from scipy.optimize import linprog

def heights(n):
    N = 1 << n
    if n == 3:
        return np.array([(-1) ** bin(x).count("1") for x in range(N)], float), 2
    rows = [(1 << n) - 1]
    for b in range(3):
        m = 0
        for j in range(n):  # coordinate j has label j+1
            if ((j + 1) >> b) & 1:
                m |= 1 << j
        rows.append(m)
    co = [27, 9, 3, 1]
    h = [sum(c * (-1) ** bin(x & r).count("1") for c, r in zip(co, rows)) for x in range(N)]
    return np.array(h, float), 4

for n in (3, 7):
    h, T = heights(n)
    N = 1 << n
    pc = lambda x: bin(x).count("1")
    mingap = 1e9; nf = 0; worst = None
    for M in range(N):
        if n - pc(M) < T + 1:
            continue
        D = (N - 1) ^ M
        free = [j for j in range(n) if (D >> j) & 1]
        f = M
        while True:
            corners = []; sub = D
            while True:
                corners.append(f | sub)
                if sub == 0: break
                sub = (sub - 1) & D
            A = np.array([[1.0] * len(corners)] + [[float((c >> j) & 1) for c in corners] for j in free])
            bvec = np.array([1.0] + [0.5] * len(free))
            res = linprog(np.array([h[c] for c in corners]), A_eq=A, b_eq=bvec, bounds=(0, None), method="highs")
            assert res.status == 0
            pair = min((h[c] + h[c ^ D]) / 2 for c in corners)
            g = pair - res.fun; nf += 1
            if g < mingap: mingap = g; worst = (M, f)
            if f == 0: break
            f = (f - 1) & M
    # zero-height / minimum set check: centre covered by a diameter-T set exists?
    print("n=%d T=%d faces=%d min gap=%.9f worst=%s %s" % (n, T, nf, mingap, worst, "PASS" if mingap > 0.5 else "FAIL"))
