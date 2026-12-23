# Underlag: delanalysene bak `forskningsretninger.md`

Denne mappen har de tre delanalysene som ble skrevet av egne underagenter mens `forskningsretninger.md` ble laget (17. og 18. desember 2026), sammen med data og skript. De er lagt ved slik at hvert tall og hvert forslag i hovednotatet kan etterprøves.

**Innholdet er delanalysenes egne resultater.** Det er ikke gjentatt av den som satte sammen hovednotatet, bortsett fra det som står som kontrollert i Tabell B1 (vedlegg B i hovednotatet). Behandle det som utkast og som upålitelig data til det er sjekket. Poengene her er delanalysenes egne og kan avvike fra de endelige i `poengtabell/forslag.tsv`.

## Filer

Stier i teksten er gitt fra repoets rot (for eksempel `strukturoppslag/README.md`). I tabellene under er filnavnene relative til `underlag/`.

| Fil eller mappe | Innhold |
|---|---|
| `spor-a-asn106.md` | Delanalyse A: Asn106, retning og funksjonell rolle. Strukturell rekognosering, rollene H1–H7, MD-kampanje, forslagene A1–A12, beslutningsmatrise, porter K1–K6, varianter og prediksjonene PA0–PA16 |
| `spor-b-kanaler.md` | Delanalyse B: kanaler, dynamikk og protonering. Ringmål, PROPKA, forslagene B1–B15, porter G0–G3, variantblokker og prediksjonene P1–P6 |
| `spor-c-eksperimenter.md` | Delanalyse C: forsøkene C0–C12 med beslutningsmatrise, og litteraturkontroll av 23 påstander |
| `data/` | Tabeller og målinger delanalysene bygger på (se under) |
| `skript/` | Skriptene delanalysene brukte (se under) |

## Hva er endret i forhold til originalene

- Interne arbeidsnavn og lokale filstier er fjernet eller erstattet. Stier til skript og data peker nå på mappene her.
- Hver fil har fått en topptekst med et begrepskart mot hovednotatet og en liste over rettelser og forbehold.
- Delanalyse A (tre deler) og delanalyse C (to deler) er satt sammen til én fil hver. Overskriftsnivåene i C er forskjøvet ett trinn.
- Teksten er ellers beholdt slik delanalysen skrev den. Der delanalysene har feil, står rettelsen i toppteksten og i kapittel 7 i hovednotatet, ikke som stille endring i teksten. Unntaket er årstallet for Zn/Tb-artikkelen (2003), som delanalyse C selv hadde rettet.

## Begrepskart

Delanalysene brukte egne navn som kolliderer med navn i hovednotatet.

| I delanalysen | I hovednotatet |
|---|---|
| Rollene H1–H7 (A) | N1–N7 (Tabell 11) |
| Porter K1–K6 (A) | Porter 2, 3, 5, 6, 7 og 8 (Tabell 9) |
| Porter G0–G3 (B) | G0 og G2 er port 3 «Metall», G1 er port 4 «Stabilitet» og G3 er port 6 «Barriererealisme». Har ikke noe med forslagene G1–G3 å gjøre |
| Variantblokkene A0, A1, E, X, F, C, S og PROX (B) | «Blokk A0» osv. i spor C. Blokk A1 er noe annet enn forslag A1 |
| «Blokk C1–C5» (A) | Tre undergrupper av blokk C i C2 (G60E, V22I med A105F, R104K med A108E). Har ikke noe med forsøkene C1–C5 å gjøre |
| Forslag A3, A11, A12, B13 | Slått sammen med D2, C3, C9 og A1. D4 er slått sammen med A2 |
| Prediksjonene PA0–PA16 (A) og P1–P6 (B) | Føres inn i prediksjonsloggen (F3) |

## Data (`data/`)

| Fil | Innhold | Opphav |
|---|---|---|
| `huhf_lignende_oppforinger.tsv` | 160 PDB-oppføringer med minst 50 % av HuHFs 6-merer. Kolonner: PDB-kode, antall kandidatkjeder, andel delte 6-merer, navn | `skript/spor-b/seqres_count.py` på `pdb_seqres.txt.gz` (PDB-speil 1. januar 2026). Overskriftsraden er lagt til, ellers uendret. **Grovt k-mer-filter, ikke validert:** kategoriene kan inneholde varianter, fusjoner og andre arter |
| `andre_ferritiner_oppforinger.tsv` | Øvrige oppføringer med ferritinlignende navn (559). Kolonner: PDB-kode, antall kandidatkjeder, navn | Som over. Overskriftsraden er lagt til |
| `ringmaal_3AJO.json`, `ringmaal_7A6A.json`, `ringmaal_7URH.json`, `ringmaal_7USN.json`, `ringmaal_8CU8.json` | Ringmål og akseradier for tre- og firefoldskanalene i hel kapsel (nøkler: `label`, `info`, `3fold`, `4fold`) | `skript/spor-b/rings.py`. **Ikke gjentatt av hovedforfatteren.** I 8CU8 er kjedene nesten identiske kopier, så variasjonen mellom «uavhengige» kanaler er modelleringsvariasjon og ikke uavhengige målinger |
| `propka_ringrester.tsv` | pKₐ for utvalgte karboksylatrester i ringene, per kjede (24 kjeder per modell): 7USN FTN-1 Glu131, Glu135, Glu166 og Glu167. 7URH FTN-2 Asp127, Glu130, Glu131 og Glu166. 3AJO HuHF Asp131, Glu134 og Glu167 | `skript/propka_ringrester.py` på PROPKA 3.5.1-utdata for protein-bare 24-merer (laget av delanalyse B, `skript/spor-b/make_asm_pdb.py`). Medianene for Glu131 er kontrollert mot utdatafilene (FTN-1 6,15 og FTN-2 4,79). PROPKA er upålitelig med ±1–2 enheter. PROPKA-filene selv (ca. 10 MB) er ikke lagt ved |

## Skript (`skript/`)

Skriptene er skrevet av delanalysene (unntatt `propka_ringrester.py`) og er enkle, ikke optimaliserte og bare for lesing av strukturfiler. Jeg har søkt gjennom dem etter nettverkskall, delprosesser og sletting (ingen funnet), men ikke lest dem linje for linje. Se dem som dokumentasjon av hvordan tallene ble funnet, og ikke som en erstatning for prosjektets egne verktøy.

| Skript | Hva det gjør |
|---|---|
| `spor-a/survey.py` | Oversikt over assemblies, kjeder, metaller og rester rundt Asn106 |
| `spor-a/recon_site.py`, `spor-a/recon_site2.py` | Asn106-miljø og ferroksidasesenter per kjede, med krystallsymmetri (`recon_site2.py` er den nyere og tar også alternative posisjoner) |
| `spor-a/geom_path.py`, `spor-a/geom_ext.py` | Radiell geometri, symmetriakser og en grov statisk stisøk (Fe-sete mot hulrom, og trefoldskanalens indre utgang mot Fe-sete). Kvalitativt, uten hydrogener |
| `spor-a/superpose_fc.py` | Superponerer FC-omgivelsene i 7URH, 7USN og 3AJO og sammenligner posisjoner |
| `spor-a/vacancy.py` | Koordinasjonsgeometri rundt Fe og retningen til den ledige koordinasjonsposisjonen |
| `spor-a/block_dist.py` | Minste tungatomavstand fra metall til utvalgte rester, med krystallsymmetri |
| `spor-a/chain_identity.py` | RMSD mot kjede A per region i 8CU8 (er kjedene identiske kopier?) |
| `spor-a/apo_water.py` | Vann i ND2-posisjonen: superponerer HuHF (7A6A) på 7URH og måler nærmeste vann |
| `spor-a/sf_cols.py` | Kolonner i en strukturfaktorfil (SF-mmCIF) |
| `spor-b/rings.py` | Ringmål, aksegeometri og telling av titrerbare rester rundt tre- og firefoldsaksene |
| `spor-b/make_asm_pdb.py` | Skriver protein-bare PDB-filer av 24-meren til PROPKA |
| `spor-b/propka_map.py` | Kobler PROPKA-verdier til kanalgeometri |
| `spor-b/seqres_count.py` | Teller ferritinlignende oppføringer i `pdb_seqres.txt.gz` |
| `spor-c/fe_dist_check.py` | Kontrollerer avstander til det modellerte Fe i FC for valgte posisjoner |
| `propka_ringrester.py` | Henter pKₐ for utvalgte ringrester fra PROPKA-utdata og skriver `data/propka_ringrester.tsv` |

**Kontroll etter stirensingen.** Skriptene hadde absolutte stier til en arbeidsmappe som ikke finnes her. De er byttet ut med kommandolinjeargumenter, og bruksanvisningene i overskriftene bruker `python3 -I`. Jeg kjørte `fe_dist_check.py`, `chain_identity.py` og `superpose_fc.py` på nytt på de samme strukturfilene og fikk utdata identisk med originalen. `apo_water.py` ga de samme linjene som originalen bortsett fra tre avsluttende linjer (metall og vann innen 3,2 Å fra Fe-posisjonen) som originalutdataene hadde, men som skriptet slik det nå står, ikke skriver. De øvrige skriptene er bare syntakssjekket og ikke kjørt på nytt.

**Kjøring.** Strukturfilene hentes fra PDB-speilet som er beskrevet i `strukturoppslag/README.md`. Nedlastede filer er data og ikke kode: legg dem i en egen mappe, kjør skriptene fra en annen mappe, send filstiene som argumenter, og kjør Python med `-I`. Pakkene er de samme som i `strukturoppslag/requirements.txt` (gemmi, numpy, scipy og biopython). PROPKA 3.5.1 må kjøres separat på PDB-filene fra `make_asm_pdb.py`. Utdatafilene (`.pka`) leses av `propka_map.py` og `propka_ringrester.py`.

```bash
D=/sti/til/data    # mappe utenfor repoet med <PDB-kode>/<pdb-kode>.cif.gz
python3 -I underlag/skript/spor-c/fe_dist_check.py $D
python3 -I underlag/skript/spor-a/chain_identity.py $D/8CU8/8cu8.cif.gz
```
