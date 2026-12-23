# Strukturoppslag til `forskningsretninger.md`

Denne mappen inneholder skriptene og resultatene bak kapittel 2 («Foreløpig strukturoppslag») og vedlegg A i `forskningsretninger.md`. Alt er **[Strukturoppslag]**: tall lest direkte av deponerte koordinater og sekvenser. Det er ikke gjort modellbygging, elektrostatikk eller dynamikk, og ingenting er hentet fra rapportens arbeidsmappe (som ikke ligger i repoet).

Skriptene er skrevet i en sesjon uten tilgang til rapportens rørledning. De er enkle og ikke optimaliserte, og de bør ses på som dokumentasjon av hvordan tallene ble funnet og ikke som en erstatning for prosjektets egne verktøy.

## Datagrunnlag

Strukturene og sekvensene ble hentet fra et speil av PDB-arkivet med datostempel 1. januar 2026 (AWS Open Data). Stien til en struktur har de to midterste tegnene i den små PDB-koden som mappenavn, for eksempel `ur` for `7urh`.

```bash
mkdir -p data/7URH
curl -fsSL -o data/7URH/7urh.cif.gz \
  "https://pdbsnapshots.s3.amazonaws.com/20260101/pub/pdb/data/structures/divided/mmCIF/ur/7urh.cif.gz"
mkdir -p data/pdb_seqres
curl -fsSL -o data/pdb_seqres/pdb_seqres.txt.gz \
  "https://pdbsnapshots.s3.amazonaws.com/20260101/pub/pdb/derived_data/pdb_seqres.txt.gz"
```

Strukturene som er brukt: 7URH (FTN-2), 8CU8 (FTN-2), 7USN (FTN-1), 3AJO (HuHF) og 7A6A (HuHF K86Q) fra rapporten, og 3E6R, 3VNX, 4ZLW, 2JD6, 3OJ5, 3R2H, 7U5L og 9BXP til sammenligning. 3KA3 (froske-M-ferritin med Mg) og 7O6D (humant mitokondrieferritin, Fe(II)-lastet) ble bare kontrollert for at de finnes, og er ikke brukt i tallene. Kontrollsummene står i `resultater/inndata_sha256.txt`, slik at man kan se om filene er de samme. Metadata for hver oppføring står i `resultater/entry_meta.tsv`.

Nedlastede filer er data og ikke kode. Legg dem i en egen mappe, kjør skriptene fra en annen mappe, og gi filstiene som argumenter. Kjør Python med `-I`, slik at ingen fil i arbeidsmappen lastes som modul.

## Miljø

Python 3.13 med pakkene i `requirements.txt` (gemmi, numpy, scipy og biopython). Skriptene bruker bare lesing.

```bash
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

## Skript

| Skript | Hva det gjør | Hovedresultat |
|---|---|---|
| `inspect_entry.py` | Sammendrag av en mmCIF-fil: enheter, montasjer, metaller og valgte rester | Kontroll av filene |
| `entry_meta.py` | Tittel, organisme, metode og oppløsning for hver fil | `entry_meta.tsv` |
| `fc_check.py` | Kontroll av nummerering og Fe-ligander i ferroksidasesenteret, kjede A | `fc_nummerering.txt` |
| `asn106_fe_contacts.py` | Avstander fra Fe til Asn106 og Fe-ligandene, med okkupans, B-faktor og alternative posisjoner | `asn106_fe_kontakter.txt` |
| `site_geometry.py` | Radiell geometri rundt ferroksidasesenteret i hel kapsel (8CU8) | `site_geometri_8CU8.txt` |
| `huhf_vann_ved_nd2.py` | Superponerer HuHF-oppføringer på 7URH og lister metaller og vann nær Asn106 ND2-posisjonen og Fe-posisjonen | `huhf_vann_ved_nd2.txt` |
| `chain_copies_check.py` | Sammenligner de 24 kjedene i 8CU8 med kjede A (Cα-RMSD og RMSD for valgte rester) | `kjedekopier_8CU8.txt` |
| `ftn_diff_map.py` | Global justering av FTN-1 og FTN-2 og geometri for de 36 forskjellene i 8CU8 | `ftn_diff_map.tsv`, `ftn_diff_map_log.txt` |
| `ferritin_conservation.py` | Konservering på utvalgte posisjoner blant ferritiner i `pdb_seqres` (klynger ved 95 % identitet) | `pdbwide_*.tsv`, `pdbwide_log.txt` |
| `make_diff_table.py` | Setter sammen vedlegg A: blokkinndeling, HuHF-ekvivalent og antall klynger | `forskjeller_36.md` |

## Gjenskaping

Kommandoene antar at dataene ligger i `data/<PDB-kode>/<pdb-kode>.cif.gz` og at `PY` er Python fra miljøet over.

```bash
PY=.venv/bin/python
D=data
mkdir -p ut

# nummerering og metadata
for p in 7URH/7urh 7USN/7usn 8CU8/8cu8 3AJO/3ajo; do $PY -I skript/fc_check.py $D/$p.cif.gz A; done > ut/fc_nummerering.txt
$PY -I skript/entry_meta.py $D/7URH/7urh.cif.gz $D/7USN/7usn.cif.gz $D/8CU8/8cu8.cif.gz > ut/entry_meta.tsv

# Fe–Asn106 og radiell geometri
for p in 7URH/7urh 8CU8/8cu8 7USN/7usn; do $PY -I skript/asn106_fe_contacts.py $D/$p.cif.gz A; done > ut/asn106_fe_kontakter.txt
$PY -I skript/site_geometry.py $D/8CU8/8cu8.cif.gz 23 57 58 60 61 103 104 105 106 107 108 128 135 136 137 139 > ut/site_geometri_8CU8.txt

$PY -I skript/chain_copies_check.py $D/8CU8/8cu8.cif.gz 106 61 23 127 130 131 > ut/kjedekopier_8CU8.txt
$PY -I skript/huhf_vann_ved_nd2.py $D/7URH/7urh.cif.gz $D/3AJO/3ajo.cif.gz $D/7A6A/7a6a.cif.gz > ut/huhf_vann_ved_nd2.txt

# forskjellskart, konservering og vedlegg A
$PY -I skript/ftn_diff_map.py $D/8CU8/8cu8.cif.gz $D/7URH/7urh.cif.gz $D/7USN/7usn.cif.gz $D/3AJO/3ajo.cif.gz ut/ftn_diff_map.tsv
$PY -I skript/ferritin_conservation.py $D/pdb_seqres/pdb_seqres.txt.gz $D/7URH/7urh.cif.gz $D/7USN/7usn.cif.gz $D/3AJO/3ajo.cif.gz ut/pdbwide
python3 -I skript/make_diff_table.py ut/ftn_diff_map.tsv ut/pdbwide_consensus_all.tsv ut/forskjeller_36.md
```

Resultatene i `resultater/` ble laget med disse kommandoene (`entry_meta.py` ble kjørt på alle 15 strukturfilene). En ny kjøring ga identiske tabeller, men det er ikke sjekket på en annen maskin. I `ftn_diff_map_log.txt` er en lokal absolutt sti byttet ut med `ut/ftn_diff_map.tsv`, ellers er utdataene slik skriptene skrev dem.

## Slik leses resultatene

- **FTN-nummer** er `auth_seq_id` i 7URH, 7USN og 8CU8. HuHF-nummeret er FTN + 4 fra ferroksidasesenteret gjennom trefoldskanalen og FTN + 7 i firefoldsområdet. HuHF-tilordningen i `ftn_diff_map.tsv` er bare pålitelig for FTN ≤ 135 og for 158–165. `make_diff_table.py` merker resten som usikker.
- **Kolonnen «region»** i `ftn_diff_map.tsv` er en tidlig merking med 8 Å-terskel og er erstattet av blokkinndelingen (12 Å) i `forskjeller_36.md`. I den tidlige merkingen er G60 merket «FC-nær» fordi ryggradsatomene ligger 7,2 Å fra Fe, mens sidekjeden ligger 11,2 Å unna. Bruk blokkinndelingen.
- **Avstandene** er minste tungatomavstand fra resten til Fe eller til symmetriaksen i 8CU8, midlet over kjedene. De 24 kjedene i 8CU8 er praktisk talt identiske kopier og ikke uavhengige observasjoner: Cα-RMSD mot kjede A er høyst 0,015 Å, og ferroksidasesenteret og Asn106 er like innen 0,003 Å. Unntakene er Glu131 i trefoldskanalen, som er modellert i tre konformasjoner (fire kjeder som kjede A, 18 kjeder med 2,7 Å forskjell og to med 2,5 Å), og Asp127 i kjede P (1,1 Å). Se `resultater/kjedekopier_8CU8.txt`.
- **Konserveringstallene** gjelder 41 H-lignende klynger i PDB (minst seks av sju ferroksidasesenter-posisjoner er lik EYEEHEQ). FTN-1 og FTN-2 inngår selv. PDB er skjevt utvalgt mot menneske, hest, mus og bakterier, så tallene sier noe om hva som er vanlig i PDB og ikke i ferritinfamilien.

## Begrensninger

- Alt er statisk og bygger på deponerte modeller. FTN-1 er representert ved én struktur (7USN).
- Bare ett Fe per underenhet er modellert i FTN-modellene (okkupans 0,5–0,8). Oksidasjonstilstanden i krystallene er ikke bestemt.
- Elektrontettheten er ikke undersøkt. Strukturfaktorene til 7URH og 7USN finnes i arkivet, men uten ferdige kartkoeffisienter, så re-raffinering kreves.
- Konserveringsanalysen velger kjeder etter navn («ferritin», «bacterioferritin» eller «ftn») og lengde (120–260 rester). Ferritinlignende proteiner med andre navn er ikke med.
