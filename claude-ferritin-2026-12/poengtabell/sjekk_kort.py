#!/usr/bin/env python3
"""Sjekker at poengene i forslagskortene stemmer med forslag.tsv.

Bruk: python3 -I poengtabell/sjekk_kort.py <forslag.tsv> <dokument.md> [<dokument2.md> ...]
Finner overskrifter '#### ID. Tittel' og linjer med 'D n · M n · R n · T n → G n (x) · V n · **P n**'.
"""
import csv, math, re, sys

def avrund(x):
    return int(math.floor(x + 0.5 + 1e-9))

tsv = {}
with open(sys.argv[1], newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        tsv[r["id"]] = r

head = re.compile(r"^#### ([A-G]\d+[ab]?)\.\s")
pt = re.compile(r"D (\d) · M (\d) · R (\d) · T (\d) → G (\d) \(([\d,]+)\) · V (\d)(?: \(betinget\))? · \*\*P (\d+)\*\*")
seen = set()
bad = 0
for path in sys.argv[2:]:
    cur = None
    for line in open(path, encoding="utf-8"):
        m = head.match(line)
        if m:
            cur = m.group(1)
            continue
        m = pt.search(line)
        if m and cur:
            D, M, R, T, G, Gu, V, P = m.groups()
            D, M, R, T, G, V, P = map(int, (D, M, R, T, G, V, P))
            gu = (D + M + R + T) / 4
            ok = []
            if avrund(gu) != G: ok.append(f"G {G} != avrundet {avrund(gu)}")
            if G * V != P: ok.append(f"P {P} != G*V {G*V}")
            fmt = f"{gu:.2f}".rstrip("0")
            if fmt.endswith("."):
                fmt += "0"
            fmt = fmt.replace(".", ",")
            if fmt != Gu: ok.append(f"G uavr. {Gu} != {fmt}")
            t = tsv.get(cur)
            if t is None:
                ok.append("ikke i TSV")
            else:
                for k, v in zip("DMRTV", (D, M, R, T, V)):
                    if int(t[k]) != v: ok.append(f"{k}: kort {v} != TSV {t[k]}")
            seen.add(cur)
            if ok:
                bad += 1
                print(f"{path.split('/')[-1]}: {cur}: " + "; ".join(ok))
missing = sorted(set(tsv) - seen)
print(f"kort funnet: {len(seen)}; avvik: {bad}; i TSV uten kort: {missing}")
