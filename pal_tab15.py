import json, re, sys
cert, tex = sys.argv[1], sys.argv[2]
c = json.load(open(cert))
want = {tuple(s): h for s, h in zip(c["scores"], c["height"])}
t = open(tex, encoding="utf8").read()
blk = t[t.index("a value $s$ repeated"):t.index(r"\label{tab:fifteen}")]
got = {}
for line in blk.splitlines()[1:]:
    m = re.match(r"^\$(.*)\$ & \$(\d+)\$", line.strip())
    if not m:
        continue
    vals = []
    for tok in m.group(1).split(","):
        tok = tok.replace(r"\ ", "").strip()
        mm = re.match(r"^\(?(-?\d+)\)?(?:\^\{(\d+)\})?$", tok)
        assert mm, tok
        vals += [int(mm.group(1))] * int(mm.group(2) or 1)
    assert len(vals) == 16, vals
    got[tuple(sorted(vals))] = int(m.group(2))
print(len(got), "rows; table matches certificate:", got == want)
