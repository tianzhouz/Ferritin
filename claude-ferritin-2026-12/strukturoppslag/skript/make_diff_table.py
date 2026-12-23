#!/usr/bin/env python3
"""Bygger tabellen over de 36 forskjellene mellom FTN-1 og FTN-2 (vedlegg A i forslagsfilen).

Bruk: python3 -I make_diff_table.py <ftn_diff_map.tsv> <pdbwide_consensus_all.tsv> <ut.md>

Blokkinndeling (terskel 12 Å, geometri fra 8CU8):
  FC-skall : <= 12 Å fra Fe, men > 12 Å fra egen symmetriakse
  bro      : <= 12 Å fra Fe og <= 12 Å fra trefoldsaksen (kanalutløp mot FC)
  trefold  : <= 12 Å fra trefoldsaksen, > 12 Å fra Fe
  firefold : <= 12 Å fra firefoldsaksen
  distal   : ingen av delene
HuHF-ekvivalenten brukes bare der tilordningen er pålitelig (FTN <= 135 med +4, og 158-165 med +7).
"""
import csv
import sys

THR = 12.0


def blokk(d_fe, d3, d4):
    near_fe = d_fe <= THR
    near3 = d3 <= THR
    near4 = d4 <= THR
    if near_fe and near3:
        return "bro"
    if near_fe:
        return "FC-skall"
    if near3:
        return "trefold"
    if near4:
        return "firefold"
    return "distal"


def hent(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(diff_path, cons_path, out_path):
    diff = hent(diff_path)
    cons = {r["FTN_pos"]: r for r in hent(cons_path)}
    rader = []
    teller = {}
    pålitelig = 0
    lik2 = 0
    lik1 = 0
    for r in diff:
        pos = int(r["auth_FTN"])
        a1, a2 = r["FTN1"], r["FTN2"]
        d_fe = float(r["d_Fe(A)"])
        d3 = float(r["d_trefoldsakse(A)"])
        d4 = float(r["d_firefoldsakse(A)"])
        b = blokk(d_fe, d3, d4)
        teller[b] = teller.get(b, 0) + 1
        hu = r["HuHF(rest+nr)"]
        hu_aa, hu_nr = hu[0], hu[1:]
        trygg = pos <= 135 or pos in (158, 162)
        if trygg:
            pålitelig += 1
            if hu_aa == a2:
                tag = "= FTN-2"
                lik2 += 1
            elif hu_aa == a1:
                tag = "= FTN-1"
                lik1 += 1
            else:
                tag = "ingen"
            hu_txt = f"{hu_aa}{hu_nr} ({tag})"
        else:
            hu_txt = "usikker tilordning"
        c = cons[str(pos)]
        pdb_txt = (
            f"{c['FTN1']} {c['n_FTN1_rest']} / {c['FTN2']} {c['n_FTN2_rest']}"
            f" (vanligst {c['vanligste']} {c['n_vanligste']})"
        )
        sjeldnest = c["sjeldnest"].replace(" sjeldnere", "")
        sjeldnest = {"FTN-1": "FTN-1", "FTN-2": "FTN-2", "lik": "lik"}.get(sjeldnest, sjeldnest)
        rader.append(
            f"| {pos} | {a1}→{a2} | {b} | {d_fe:.1f} | {d3:.1f} | {d4:.1f} | {hu_txt} | {pdb_txt} | {sjeldnest} |"
        )
    with open(out_path, "w") as fh:
        fh.write(
            "| FTN | FTN-1→FTN-2 | Blokk | d(Fe) Å | d(3-fold) Å | d(4-fold) Å | HuHF-ekvivalent | "
            "Klynger (av 41) med FTN-1-resten / FTN-2-resten | Sjeldnest |\n"
        )
        fh.write("|---|---|---|---|---|---|---|---|---|\n")
        fh.write("\n".join(rader) + "\n")
    print("blokker:", teller, "n =", sum(teller.values()))
    print("pålitelig HuHF-tilordning:", pålitelig, " = FTN-2:", lik2, " = FTN-1:", lik1)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
