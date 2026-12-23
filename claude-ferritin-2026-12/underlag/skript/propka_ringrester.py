#!/usr/bin/env python3
"""Leser pKa-verdier for utvalgte ringrester fra PROPKA-utdata (SUMMARY OF THIS PREDICTION) og skriver en tabell.

Bruk: python -I propka_ringrester.py <ut.tsv> <label1> <fil1.pka> [<label2> <fil2.pka> ...]
Kolonner i ut.tsv: modell, rest, kjede, pKa. Medianer og spenn skrives til standard utskrift.
Kun lesing. PROPKA-filene er laget av delanalyse B (protein-only 24-mer fra deponert montasje, PROPKA 3.5.1).
"""
import re
import statistics as st
import sys

RESTER = [("GLU", 131), ("GLU", 130), ("ASP", 127), ("GLU", 166), ("GLU", 167), ("ASP", 131), ("GLU", 134), ("GLU", 135)]


def les(path):
    on = False
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if "SUMMARY OF THIS PREDICTION" in line:
                on = True
                continue
            if on:
                m = re.match(r"\s+([A-Z]{3})\s+(\d+)\s+(\S)\s+([-\d.]+)\s+([-\d.]+)", line)
                if m and (m.group(1), int(m.group(2))) in RESTER:
                    rows.append((m.group(1) + m.group(2), m.group(3), float(m.group(4))))
    return rows


def main():
    out = sys.argv[1]
    args = sys.argv[2:]
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("modell\trest\tkjede\tpKa\n")
        for label, path in zip(args[0::2], args[1::2]):
            rows = les(path)
            for rest, kjede, pka in rows:
                fh.write(f"{label}\t{rest}\t{kjede}\t{pka:.2f}\n")
            by = {}
            for rest, kjede, pka in rows:
                by.setdefault(rest, []).append(pka)
            for rest, v in sorted(by.items()):
                print(f"{label:11s} {rest:7s} n={len(v):2d} median {st.median(v):5.2f} spenn {min(v):5.2f}-{max(v):5.2f}")


if __name__ == "__main__":
    main()
