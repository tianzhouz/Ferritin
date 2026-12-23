#!/usr/bin/env python3
"""Regner G og P for alle forslag og lager oversiktstabellen (markdown).

Bruk: python3 -I poengtabell/lag_oversikt.py <ut.md> <forslag.tsv> [<forslag2.tsv> ...]
Kolonner i hver TSV: id, spor, tittel, fase, D, M, R, T, V, avh.
G = gjennomsnitt av D, M, R, T. Avrundet G rundes opp ved x,5. P = (avrundet G) * V.
Sorterer etter P (synkende), deretter G (uavrundet, synkende), deretter V, deretter ID.
"""
import csv
import math
import sys


def avrund(x):
    return int(math.floor(x + 0.5 + 1e-9))


def les(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["id"].strip():
                continue
            for k in ("D", "M", "R", "T", "V"):
                r[k] = int(r[k])
                if not 1 <= r[k] <= 7:
                    raise ValueError(f"{r['id']}: {k}={r[k]} utenfor 1-7")
            r["Gu"] = (r["D"] + r["M"] + r["R"] + r["T"]) / 4
            r["G"] = avrund(r["Gu"])
            r["P"] = r["G"] * r["V"]
            rows.append(r)
    return rows


def fmt(x):
    s = f"{x:.2f}".rstrip("0")
    if s.endswith("."):
        s += "0"
    return s.replace(".", ",")


def main():
    ut = sys.argv[1]
    rows = []
    for p in sys.argv[2:]:
        rows += les(p)
    ids = [r["id"] for r in rows]
    dup = {i for i in ids if ids.count(i) > 1}
    if dup:
        raise SystemExit(f"Dupliserte ID-er: {sorted(dup)}")
    rows.sort(key=lambda r: (-r["P"], -r["Gu"], -r["V"], r["id"]))
    lines = [
        "| Nr. | ID | Forslag | Fase | D | M | R | T | G | V | P | Avhenger av |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for i, r in enumerate(rows, 1):
        lines.append(
            f"| {i} | {r['id']} | {r['tittel']} | {r['fase']} | {r['D']} | {r['M']} | {r['R']} | {r['T']} "
            f"| {r['G']} ({fmt(r['Gu'])}) | {r['V']} | **{r['P']}** | {r['avh']} |"
        )
    with open(ut, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"{len(rows)} forslag skrevet til {ut}")
    # kontrolltall
    for r in rows[:12]:
        print(f"{r['id']:5s} G={r['Gu']:.2f}->{r['G']} V={r['V']} P={r['P']} fase {r['fase']}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main()
