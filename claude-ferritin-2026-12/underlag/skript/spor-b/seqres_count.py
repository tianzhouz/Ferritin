#!/usr/bin/env python
"""Count ferritin-like entries in pdb_seqres.txt.gz (delanalyse B, B9 feasibility).
Usage: python -I seqres_count.py <pdb_seqres.txt.gz> <3ajo.cif.gz> <outdir>
"""
import sys, gzip, re, os, json
from collections import defaultdict, Counter
import gemmi

seqres, ref_cif, outdir = sys.argv[1:4]
st = gemmi.read_structure(ref_cif)
st.setup_entities()
huhf = ''.join(gemmi.one_letter_code([r for r in st.entities[0].full_sequence]))
print('HuHF reference (3AJO entity 1) length', len(huhf))

def kmers(s, k=6):
    return {s[i:i + k] for i in range(len(s) - k + 1)}
K_HU = kmers(huhf)

pat = re.compile(r'ferritin|\bFTH1\b|\bFTL\b|\bFTN|bacterioferritin|\bBFR\b|\bFTMT\b', re.I)
entries = defaultdict(list)  # id -> list of (chain, length, name, seq)
n = 0
with gzip.open(seqres, 'rt') as fh:
    hdr = None
    for line in fh:
        if line.startswith('>'):
            hdr = line.strip()
        else:
            if hdr is None:
                continue
            m = re.match(r'>(\w{4})_(\S+) mol:(\w+) length:(\d+)\s+(.*)', hdr)
            hdr = None
            if not m or m.group(3) != 'protein':
                continue
            pid, ch, mol, ln, name = m.groups()
            seq = line.strip()
            ln = int(ln)
            if pat.search(name) or (140 <= ln <= 200 and len(K_HU & kmers(seq)) / max(len(K_HU), 1) > 0.35):
                entries[pid].append((ch, ln, name, seq))
            n += 1
print('protein chains scanned:', n, ' candidate entries:', len(entries))

huhf_like, other_named = [], []
for pid, chs in entries.items():
    fr = [len(K_HU & kmers(s)) / len(K_HU) for _, _, _, s in chs]
    best = max(fr)
    if best > 0.5:
        huhf_like.append((pid, len(chs), round(best, 2), chs[0][2]))
    elif any(pat.search(c[2]) for c in chs):
        other_named.append((pid, len(chs), chs[0][2]))
print('entries with a chain sharing >50% of HuHF 6-mers (roughly >=85% identity to HuHF):', len(huhf_like))
cc = Counter(c for _, c, _, _ in huhf_like)
print('  ASU polymer-chain-count distribution (HuHF-like):', sorted(cc.items()))
nm = Counter(x[3].upper() for x in huhf_like)
print('  top names:', nm.most_common(6))
print('other ferritin-named entries (not HuHF-like):', len(other_named))
cc2 = Counter(c for _, c, _ in other_named)
print('  ASU chain-count distribution:', sorted(cc2.items()))
nm2 = Counter(x[2].upper() for x in other_named)
print('  top names:', nm2.most_common(10))
os.makedirs(outdir, exist_ok=True)
with open(os.path.join(outdir, 'huhf_like_entries.tsv'), 'w') as fh:
    for r in sorted(huhf_like):
        fh.write('\t'.join(map(str, r)) + '\n')
with open(os.path.join(outdir, 'other_ferritin_entries.tsv'), 'w') as fh:
    for r in sorted(other_named):
        fh.write('\t'.join(map(str, r)) + '\n')
# C. elegans-like quick look: any entry whose chain shares >40% 6-mers with FTN-1/FTN-2 is probably 7USN/7URH/8CU8 etc.
