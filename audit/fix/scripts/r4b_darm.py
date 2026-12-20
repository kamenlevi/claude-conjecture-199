#!/usr/bin/env python3
"""R4b (for finding 12). D-arm window (19 nt starting at position 8) of each clade tRNA(CUG) vs the best-matching 19-nt window
(start offset 0..11) in every other tRNA called on the same sequence by tRNAscan-SE. Reports the best and runner-up identity."""
import re, json
from pathlib import Path
B = Path(__file__).resolve().parents[3]; T = B/"audit/fix/results/trnascan"
def read_ss(path):
    d, cur = [], None
    for line in open(path):
        m = re.match(r"(\S+)\.trna(\d+) \((\d+)-(\d+)\)\s+Length: (\d+) bp", line)
        if m: cur = dict(num=int(m.group(2)), b=int(m.group(3)), e=int(m.group(4))); d.append(cur)
        elif cur is not None and line.startswith("Type:"):
            m2 = re.match(r"Type: (\S+)\s+Anticodon: (\S+)", line); cur["type"], cur["ac"] = m2.group(1), m2.group(2)
        elif cur is not None and line.startswith("Seq: "): cur["seq"] = line[5:].strip().upper()
    return d
out = {}
for g, stem in [("AP040136", "AP040136_max"), ("ERZ28654971", "ERZ28654971")]:
    trn = read_ss(T/f"{stem}.ss")
    cug = [t for t in trn if t["ac"] == "CTG"]
    for c in cug:
        w = c["seq"][7:26]
        res = []
        for t in trn:
            if t is c: continue
            best = max(sum(a == b for a, b in zip(w, t["seq"][i:i+19])) for i in range(0, 12))
            res.append((best, f"{t['type']}({t['ac']})@{t['b']}"))
        res.sort(reverse=True)
        out[f"{g}:CUG@{c['b']}-{c['e']}"] = dict(window=w, best=res[0], runner_up=res[1], third=res[2], n_other_trnas=len(res),
                                                  vs_UUG=[r for r in res if "TTG" in r[1] and "Gln" in r[1]][:1])
(B/"audit/fix/results/r4b_darm.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
