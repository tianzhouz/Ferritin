import re, sys
from collections import Counter

path = sys.argv[1]
pat = re.compile(r"^/(\w)\s+(\w{3})\s+(\d+)\s+(\S+)\s+/(\w)\s+(\w{3})\s+(\d+)\s+(\S+)\s+([\d.]+)\s+([\d.]+)")
rows = []
for line in open(path):
    m = pat.match(line)
    if m:
        c1, r1, n1, a1, c2, r2, n2, a2, ov, d = m.groups()
        rows.append((c1, r1, int(n1), a1, c2, r2, int(n2), a2, float(ov), float(d)))
print("clashes parsed:", len(rows))
inter = [r for r in rows if r[0] != r[4]]
print("between different chains:", len(inter), "| within one chain:", len(rows) - len(inter))
cnt = Counter()
for r in rows:
    cnt[(r[1], r[2])] += 1
    cnt[(r[5], r[6])] += 1
print("residues involved:", len(cnt), "(each clash counted for both partners)")
print("most frequent residues:", ", ".join(f"{a}{n}:{c}" for (a, n), c in cnt.most_common(14)))
pore3 = {117, 121, 126, 129}
hit = [r for r in rows if r[2] in pore3 or r[6] in pore3]
print("clashes involving 3-fold pore-lining residues (117,121,126,129):", len(hit))
print("  by residue:", dict(Counter(r[2] if r[2] in pore3 else r[6] for r in hit)))
print("overlap (A): max %.2f, mean %.2f" % (max(r[8] for r in rows), sum(r[8] for r in rows) / len(rows)))
