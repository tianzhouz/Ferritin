# Delanalyse A: Asn106, retning og funksjonell rolle

> **Om denne filen.** Underlag til `forskningsretninger.md` (kapittel 6, spor A og forsøket C3). Skrevet av en underagent 17. og 18. desember 2026, i tre deler som her er satt sammen i rekkefølge (del 1: strukturell rekognosering, roller og MD-kampanje. Del 2: forslag A1–A12. Del 3: beslutningsmatrise, porter, varianter, prediksjoner og punkter som ikke er verifisert). Teksten er lett redigert: interne arbeidsnavn og lokale filstier er fjernet, og henvisninger til de andre delanalysene er gjort leselige. Innholdet er ellers delanalysens eget og er **ikke gjentatt** utenom det som er oppført som kontrollert i Tabell B1 i hovednotatet.
>
> **Begrepskart mot hovednotatet.**
>
> - Rollene **H1–H7** her er **N1–N7** i hovednotatet (Tabell 11). H5 er ikke en selvstendig rolle.
> - Delanalysens porter **K1–K6** er porter 2, 3, 5, 6, 7 og 8 i Tabell 9 (K1 «Struktur», K2 «Metall», K3 «Effekt», K4 «Barriererealisme», K5 «H1-test», K6 «Budsjett»).
> - «**Blokk C1–C5**» (grupper av andreskall-posisjoner) har ingenting med forsøkene C1–C5 å gjøre. I hovednotatet er de erstattet av tre undergrupper av blokk C i C2: G60E, V22I med A105F, og R104K med A108E.
> - Forslagene **A1–A12** står i hovednotatet med disse endringene: A3 er slått sammen med D2, A11 med C3 og A12 med C9, og B13 (fra delanalyse B) med A1. D4 er slått sammen med A2.
> - **Prediksjonene PA0–PA16** er subjektive sannsynligheter skrevet før noen MD eller nye forsøk. De føres inn i prediksjonsloggen (F3).
> - **Poengene** her er delanalysens egne. De endelige står i `poengtabell/forslag.tsv` og i kapittel 4 i hovednotatet.
>
> **Rettelser og forbehold fra hovednotatet.**
>
> - 8CU8: de 24 kjedene er identiske kopier bare i kjerneområdet (Cα, Fe, Asn106). Trefoldsringen varierer (Glu131 er modellert i tre konformasjoner, og Asp127 i kjede P avviker), se `strukturoppslag/resultater/kjedekopier_8CU8.txt`. Målingene i 8CU8 er derfor ikke 24 uavhengige observasjoner.
> - Vann ved Asn106 ND2-posisjonen: en egen kontroll (superponering på 55 ankerrester, Cα-RMSD 0,30–0,31 Å, `strukturoppslag/skript/huhf_vann_ved_nd2.py`) ga 1,09 Å fra ND2-posisjonen til det Mg-bundne vannet HOH279 i 3AJO, 0,72 Å til Val110 CG1 mot OD1-posisjonen, og 3,26 Å til nærmeste vann i 7A6A. Delanalysens tall (1,07, 0,69 og 3,29 Å) avviker litt, trolig fordi ankerrestene for superponeringen er valgt ulikt. Konklusjonen er den samme: om det sitter vann i ND2-posisjonen, avhenger av metalltilstanden (Mg²⁺ i 3AJO, Na⁺ i 7A6A), og det er ikke et generelt trekk ved HuHF.
> - «[hovedanalysen]» viser til strukturoppslaget i kapittel 2 i hovednotatet og til `strukturoppslag/`.
> - Litteraturopplysninger i delanalysen er på sammendragsnivå eller fra hukommelsen. Se kapittel 7 i hovednotatet.

---

*Opprinnelig tittel på del 1: Asn106 i FTN-2 (med FTN-1 og HuHF som sammenligning): forskningsplan, hypoteser og gjennomførbarhetsscoring.*

**Fra:** delanalyse A (underagent) · **Dato:** 17. des. 2026 · **Status:** utkast. Rapporten `kanaler-i-ferritin.md` er ikke endret.
**Merking:** [Rapport] [Strukturoppslag] [Avledet] [Forslag] [Hypotese] [Ikke verifisert] [Verifisert: kilde]. Alt jeg bare har sett som søkemotor-sammendrag, er merket «[Ikke verifisert; søkesammendrag]» fordi jeg ikke åpnet kilden. Verdier merket «grovt anslag» er ikke målt.
**Skript:** `underlag/skript/spor-a/` (survey.py, recon_site2.py, geom_path.py, geom_ext.py, superpose_fc.py, vacancy.py, sf_cols.py, chain_identity.py, block_dist.py, apo_water.py). Tekstutdata fra kjøringene er ikke lagt ved.

---

## 0. Kortversjon

1. **[Strukturoppslag] Asn106 ligger bak Fe, på yttersiden, ikke på rutene mot hulrommet.** Fe ligger 48,4–49,8 Å fra hulromssenteret; Asn106 ND2 ligger 51,3–53,8 Å og CB 53,1–54,8 Å fra senteret (7URH, 8CU8, 7USN, 3AJO). De beste statiske rutene Fe→hulrom og trefoldskanalens indre utgang→Fe har flaskehals 1,05–1,45 Å (sondradius) og kles av His61, Glu57, Glu136, Gln137 (pluss Ser140, Glu143, Lys132/139, Tyr133). Asn106 er 4,3–6,8 Å fra disse rutene. Dette er i spenning med forfatternes forslag om at Asn106 deltar i jerntransport fra ferroksidasesenteret til hulrommet [Rapport I.1, III.2 punkt 4].
2. **[Strukturoppslag] Fe···Asn106 er kortest i FTN-2 X-ray.** ND2···Fe er 2,42–2,50 Å i alle seks kjeder i 7URH (ND2 er trans til His61 ND1, 171°), 3,20 Å (konformer A) eller 4,45 Å (konformer B) i 8CU8, og 3,61–3,87 Å i 7USN (FTN-1). Rotameren skiller: χ1 trans (−160 til −167°) i 7URH og 8CU8-A, g− (−71 til −78°) i 7USN og 8CU8-B.
3. **[Strukturoppslag] Amidet kan være snudd i 7URH.** Et nitrogen på 2,44 Å fra Fe er kjemisk uvanlig; en snudd orientering (O mot Fe, NH₂ til Glu23 OE2 på 2,82 Å) er minst like bra i 6/6 kjeder med en enkel heuristikk uten H-atomer. B-faktorer gir ingen støtte for eller mot. Dette er ikke avgjort.
4. **[Strukturoppslag] HuHF har vann der FTN-2 har amidet.** Etter superponering ligger det Mg-bundne vannet HOH279 (3AJO) 1,07 Å fra 7URH ND2, og Val110 CG1 ligger 0,69 Å fra 7URH OD1. N106V er derfor en tilnærmet isosterisk polar→apolar test som bytter amidet ut med vann. **Forbehold (n = 1):** i 7A6A (HuHF, kryo-EM 1,15 Å, Na⁺ i sted A 0,60 Å fra 7URH-Fe-posisjonen) er nærmeste vann 3,29 Å fra ND2-posisjonen og Val110 CG1 1,97 Å fra den; vann i ND2-posisjonen følger altså metall- og koordinasjonstilstanden og er ikke generelt for HuHF [Strukturoppslag, `apo_water.py`]. Sjekkes bredere i A2/D4.
5. **[Strukturoppslag] Det finnes en smal grop fra yttersiden til Asn106-lommen** (sondradius 0,9–1,25 Å, 16–20 Å lang; kledd av Phe105/Ala105, Ile22/Val22, Tyr25, Gln82, Leu102). Den er ikke funnet i HuHF 3AJO. Den er en kandidat for O₂-, vann- eller protontilgang (H4) og er gjort til en eksplisitt MD-observabel.
6. **Rangering (kvalitativ, svært usikker):** sterkest strukturell støtte for H3 (andreskall/direkte ligand som stiller inn Fe-setet) og H4 (tilgang fra yttersiden), med H6 (kobling til Lys104/Phe105/Glu108) som modulator; svakest for H1 (utgangsrelé) og H2 (innløp). H1 beholdes som uttrykkelig falsifiserbar hypotese.
7. **Anbefalt start:** A2 + A1 (statisk re-sjekk, dag 0–3), A5-minimal (MD med forhåndsregistrerte observabler, uke 1–4) og samtidig A11 (kinetikk med Asn106-serie og utgangsrute-kontroller; høyest diskriminerende verdi).

---

## 1. Strukturell rekognosering (lokale oppføringer)

### 1.1 Hva som er beregnet og hva som er utledet
- **Beregnet av meg fra deponerte koordinater** (gemmi 0.7.5, numpy, scipy; kun lesing): avstander med krystallsymmetri (NeighborSearch), altlocs, χ-vinkler, superponering på Cα, radiell geometri i de fulle 24-merene (bygget fra assembly 1; 8CU8 har alle 24 kjeder i ASU), og en grov statisk ruteanalyse.
- **Ruteanalysen er grov:** rutenett 0,6 Å, vdW-radier C 1,70 / N 1,55 / O 1,52 / S 1,80 Å, ingen H-atomer, vann og ligander ikke regnet som hindringer, sondradius i steg på 0,05 Å. «Hulrom» = r ≤ (minste proteinradius − 1 Å); «utsiden» = r ≥ 71 Å. Start for Fe = punkter innen 3,5 Å fra Fe. Jeg anslår usikkerheten i sondradius til ±0,3 Å (grovt anslag). Resultatene er kvalitative.
- **Hulromssenter** = middel av alle Cα i 24-meren. 3- og 4-foldsaksene er bestemt ved å superponere Cα-settene mellom kjeder (vinkel mellom aksene 54,7–55,2°, som forventet for oktaedrisk symmetri, 54,74° [Avledet]).
- **8CU8:** de 24 kjedene er i kjerneområdet numerisk identiske kopier: etter Cα-superponering på kjede A er Cα-RMSD 0,001–0,015 Å, Fe 0,001–0,004 Å, rest 100–110 (alle tungatomer) 0,003–0,004 Å og Gln19/Glu23 0,001–0,002 Å [Strukturoppslag, `chain_identity.py`]. Asn106/Fe-målingene er derfor **ikke** 24 uavhengige observasjoner. Trefold-ringen (rest 125–133) skiller seg: RMSD mot kjede A er 0,0–1,0 Å (median 0,94 Å), altså ikke identisk i alle kjeder, i samsvar med delanalyse B sin observasjon av variasjon mellom kanalene. B-faktoren er lik for alle atomer i Asn106 i en kjede (55,8 Å² i kjede A).

### 1.2 Fe-sete og Asn106 i hver modell

**Tabell 1.** [Strukturoppslag] Fe-sete (kun ett Fe per underenhet er modellert i alle tre FTN-oppføringene).

| Oppføring | Fe/Mg okk. | B(Fe), Å² | Asn106-atom nærmest Fe, Å | Asn106 χ1 | Koordinasjon ≤ 2,7 Å (Å) |
|---|---|---|---|---|---|
| 7URH, FTN-2 X-ray, 1,47 Å, 6 kjeder (A,C,E,G,I,K) | 0,80 | 16,2–17,9 | ND2 2,42–2,50 (snitt 2,45 ± 0,03, n = 6); OD1 3,75–3,85 | −160 til −166° (trans) | 6: Glu58 OE2 2,03–2,05; Glu23 OE1 2,02–2,06; His61 ND1 2,20–2,24; 2 H₂O (2,10–2,16 og 2,28–2,38); ND2 |
| 8CU8, FTN-2 cryo-EM, 24 kjeder (identiske i Fe/Asn106-regionen) | 0,50 | 55,8–56,4 | konf. A: ND2 3,20 (OD1 4,89); konf. B: ND2 4,45 | A: −167°; B: −78° (okk. 0,5/0,5) | 4: H₂O 2,04; Glu58 OE1 2,08; Glu23 OE1 2,11; His61 ND1 2,44 |
| 7USN, FTN-1, 16 kjeder | 0,50 | 19,1–32,4 (13 av 16 kjeder lest) | ND2 3,61–3,87 (snitt 3,78 ± 0,07, n = 16); OD1 > 5 | −71 til −77° (g−; 13 av 16 lest) | 5 (kjede A–C): Glu23 OE1 1,86–1,95; Glu58 OE2 1,90–2,02; His61 ND1 2,18–2,26; 2 H₂O 2,09–2,22 |
| 3AJO, HuHF, Mg²⁺ | 1,00 | 10,1 | (Val110 CG1 4,33 fra Mg) | – | 6: Glu27 OE2 2,07; Glu62 OE2 2,10; His65 ND1 2,20; 3 H₂O (2,11; 2,18; 2,46) |

Merknader: [Strukturoppslag] i 7USN er Fe–O til Glu23/Glu58 (1,86–2,02 Å) kort for Fe(II) [Ikke verifisert: typisk 2,0–2,2 Å fra hukommelsen], så oksidasjonstilstanden i modellen er uviss. I 7URH A er ND2–Fe–His61 ND1 171°, og ND2 står 79–90° mot de øvrige ligandene: ND2 besetter en regulær oktaedrisk posisjon trans til His61. I 7USN A er samme vinkel 158°, altså peker ND2 mot samme posisjon, men Fe···ND2 er 3,8 Å.

### 1.3 Er 2,44 Å-kontakten i 7URH troverdig, og er amidet snudd?
- **Konsistens.** [Strukturoppslag] 2,42–2,50 Å i alle seks kjeder. Det utelukker en tilfeldig feil i én kjede, men de seks kjedene er bygget og raffinert likt, så konsistens beviser ikke riktig atomtilordning.
- **Geometri.** [Strukturoppslag, 7URH A] Fe ligger 1,00 Å utenfor amidplanet; ∠CG–ND2···Fe = 132°, ∠CG–OD1···Fe = 66°. Det er mer likt en karbonyl-O-kontakt i planet (≈ 25° ut av planet) enn en N-binding til π-flaten [Ikke verifisert: typiske M–O=C-vinkler 120–160° fra hukommelsen].
- **Kjemi.** [Ikke verifisert, alminnelig kunnskap] Nøytralt amid-N er en svært dårlig ligand; amid-O er normal. Fe(II)–O(amid) er typisk ≈ 2,1–2,3 Å, så 2,44 Å er langt, men ikke utelukket ved okkupans 0,8.
- **H-bondmønster.** [Strukturoppslag, 7URH A] Modellert OD1 ligger 2,82 Å fra Glu23 OE2 (akseptor–akseptor), 3,26 Å fra Gln19 NE2 (donor) og 3,21 Å fra H₂O447. Modellert ND2 har Fe 2,44, H₂O434 2,86, H₂O447/H₂O314 3,04, og Fe-bundne Glu23 OE1/Glu58 OE2 på 3,11/3,16 Å (ligand–ligand-avstander i oktaederet). Enkel snu-heuristikk uten H-atomer (donor/akseptor-typer; Fe-ligand-kontakter nøytrale; Fe teller for O og mot N) gir at snudd orientering er likeverdig eller bedre i 6/6 kjeder i 7URH (3 bedre, 3 lik) og 16/16 i 7USN (6 bedre, 10 lik), aldri dårligere. Heuristikken er grov og ikke et Reduce/MolProbity-resultat.
- **Det samlede bildet** er at den snudde modellen gir et sammenhengende mønster: amid-O → Fe (2,44 Å) og NH₂ → Glu23 OE2 (2,82 Å). Det er hovedanalysens «NH···O(Glu23)»-hypotese, men den krever da snudd orientering i 7URH (modellert ND2 har ingen fri karboksylat-O innen 3,1 Å utenom de Fe-bundne). Gln19 NE2···N(H₂) 3,26 Å ville kreve at Gln19 også snus.
- **B-faktorer er uinformative.** Kontroll: for alle andre Asn i 7URH (n = 66) er B(OD1) − B(ND2) = +1,78 ± 1,82 Å² (OD1 > ND2 i 91 %); Asn106 har +2,8. Det er typisk. I 8CU8 er B lik innen resten.
- **Tetthet.** [Strukturoppslag] Strukturfaktorer finnes på speilet for 7URH (`r7urhsf.ent.gz`, 257 733 refleksjoner) og 7USN (`r7usnsf.ent.gz`, 366 557) i 20260101-snapshoten, men bare med `F_meas_au`, `F_meas_sigma_au` og fri-flagg, **uten kartkoeffisienter**. Re-inspeksjon av amid/Fe-tettheten er dermed mulig, men krever re-raffinering (A1). Jeg har ikke gjort det. 8CU8-kartet (EMDB) ligger utenfor speilet og er ikke forsøkt hentet.
- **Vurdering:** kontakten er sannsynligvis reell som nærkontakt; om O eller N ligger der, er uavklart. Snudd amid er kjemisk mer rimelig, men ikke bevist.

### 1.4 Rotamer og FTN-1/FTN-2-forskjellen
[Strukturoppslag] 7URH: trans (χ1 −160 til −166°, χ2 −16 til −21°) i 6/6 kjeder. 8CU8: begge rotamerer med okkupans 0,5/0,5 (A: −167°, χ2 14°; B: −78°, χ2 12°). 7USN: g− (−71 til −77°) i alle 13 lest. Etter superponering på 64 Cα innen 14 Å fra Fe (RMSD 0,25 Å) er 7USN ND2 1,55 Å fra 7URH ND2 og 7USN OD1 3,40 Å fra 7URH OD1; Fe-forskyvningen er 0,27 Å. Dette er den mest konkrete strukturelle forskjellen ved Asn106 mellom proteinene og et direkte MD-mål (H6). Forbehold: krystallkontakter i 7URH (Lys104 binder N-terminalen til en nabo) kan påvirke rotameren.

### 1.5 Andre skall: Lys104, Phe105, Glu108 og Glu60
- **Lys104/Arg104** [Strukturoppslag]: NZ H-bindes til ryggradskarbonyler i N-terminalen til en nabounderenhet: Leu3 O 2,99 Å og Arg5 O 3,11 Å (7URH A), 3,20/3,41 Å (8CU8), og for FTN-1 Arg104 NH1···Arg5 O 2,85, Leu3 O 2,92, Ala4 O 3,09 Å (7USN A). Posisjon 104 er altså en grensesnittrest mot nabounderenheten.
- **Phe105** (7URH A): sidekjeden pakker mot Leu102 (3,4 Å), Ala101 (3,5), Ser109 (3,9) og Ile22 (3,9). Den berører Asn106 bare via ryggraden (CB–N 3,17 Å); ingen sidekjede–sidekjede-kontakt til Asn106 eller Fe innen 4,2 Å. Ala105 (FTN-1) pakker mot Leu102 og Ala101 (3,5 Å). En eventuell kobling til Asn106 er derfor indirekte.
- **Glu108:** OE2···Lys112 NZ 3,19 Å (7URH), nær Lys104 (3,7) og Phe105 (3,7). Ala108 (FTN-1) pakker mot Ala105/Arg104 (3,5 Å).
- **Glu60 (FTN-2; HuHF Glu64)** ligger i en karboksylatklynge: Glu57 3,2, Asp56 3,3, Glu64 3,3 Å (7URH A); Glu60 OE1···Glu64 OE2 3,32 Å tyder på at én kan være protonert ved pH 6,2 [Hypotese]. FTN-1 har Gly60 (ingen sidekjede).

### 1.6 Radiell geometri

**Tabell 2.** [Strukturoppslag] Avstander i Å fra hulromssenteret (r), fra egen 3-foldsakse (d3) og 4-foldsakse (d4); kjede A.

| Modell | r(Fe/Mg) | d3(Fe) | d4(Fe) | r(Asn106 CB / ND2) | d3(Asn106 CB) | r(Glu60 CD el. Gly60 CA) | Fe–Glu60 CD | minste/største proteinradius |
|---|---|---|---|---|---|---|---|---|
| 7URH A | 49,0 | 18,6 | 31,9 | 53,2 / 51,3 | 20,0 | 41,1 (CD) | 10,9 | 35,2 / 66,6 |
| 8CU8 A, konf. A | 49,8 | 19,0 | 32,5 | 54,8 / 52,7 | 20,7 | 42,0 (CD) | 10,8 | 36,4 / 69,1 |
| 8CU8 A, konf. B | 49,8 | 19,0 | 32,5 | 54,8 / 53,8 | 20,7 | 42,0 (CD) | 10,8 | – |
| 7USN A | 48,7 | 18,6 | 32,2 | 53,1 / 51,8 | 19,8 | 43,4 (Gly60 CA) | – | 33,7 / 68,0 |
| 3AJO A (HuHF; Val110, Glu64) | 48,4 | 18,3 | 31,8 | 53,2 / – | 19,9 | 39,3 (CD) | 10,1 | 37,1 / 67,0 |

Tolkning: Asn106 ligger 2–6 Å lenger ut radielt enn Fe og 19,4–20,7 Å fra trefoldsaksen (rapporten: 18–20 Å, samsvarer). Sidekjedens retning (CB→amid-midtpunkt) står 53° (7URH), 56° (8CU8-A), 91° (8CU8-B) og 83° (7USN) fra «rett mot hulrommet», og 26–76° fra retningen mot Fe: den peker mot Fe, ikke mot hulrommet. Hovedanalysens funn (cos −0,95 for Asn106 mot hulromsretningen; His61, Glu57, Glu60, Glu136 på hulromssiden) stemmer med mine tall. Koordinasjonsgeometrien understøtter det: i 8CU8 (4-koordinert) peker den ledige koordinasjonsretningen 59° fra Fe→ND2 og 111° fra Fe→hulrom.

### 1.7 Grov statisk ruteanalyse

**Tabell 3.** [Strukturoppslag; grov metode, se 1.1] Sondradius (Å) for flaskehalsen på beste rute; lengder i Å; tall i parentes = antall rutepunkter ved resten.

| Modell (kjede A) | Fe→hulrom | kanalutgang→Fe | Kantrester, beste rute Fe→hulrom | Min. avst. Asn106-sidekjede/CB til rute | Asn106-lomme→utsiden (sondradius; lengde) | Kantrester mot utsiden |
|---|---|---|---|---|---|---|
| 8CU8, konf. A | 1,35 | 1,35 | Glu57 (19), Glu143 (12), Glu136 (11), Ser140 (9), Gln54 (9), Glu58, His61 | 4,3 | 1,2; 19,3 | Phe105 (17), Ile22 (11), Asn106 (11), Tyr25 (10), Gln82 (5), Ala26 |
| 8CU8, konf. B | 1,35 | 1,35 | som konf. A | 5,7 | 1,25; 16,0 | Phe105 (16), Ile22 (11), Tyr25 (6), Asn106 (5) |
| 7URH | 1,5 | 1,5 | Glu57 (18), Glu136 (17), Gln137 (16), His61 (12), Glu143 (10), Ser140 (8) | 4,7 | 1,1; 19,7 | Ile22 (21), Phe105 (13), Tyr25 (12), Gln82 (5), Asn106 (5), Lys18 |
| 7USN (FTN-1) | 1,3 | 1,3 | His61 (28), Glu136 (23), Glu57 (15), Tyr133 (5), Lys132 (5) | 6,0 | 0,9; 17,1 | Tyr25 (10), Lys18 (8), Val22 (6), Glu85 (5), Asn106 (4), Ala105 (3) |
| 3AJO (HuHF) | 1,05 | 1,05 | Glu57 (12), Glu136 (7), His61 (4), Gln137 (3), Lys139 (3) | 6,2 | ingen grop ≥ 1,0 Å funnet; korteste rute går via trefoldskanalen (60 Å) | – |

Observasjoner:
1. **Rutene stemmer med litteraturens karboksylater.** Glu57 og Glu136 er de hyppigste kantrestene på både Fe→hulrom og kanalutgang→Fe i alle fire modeller. Det samsvarer med Behera & Theil (E57A og E136A svekker aktiviteten; E57/E136 ligger mellom kanalkarboksylatene og enzymsetene) [Rapport I.1]. Glu57 tilsvarer HuHF Glu61 [Avledet: FTN + 4], som Bugg et al. (2026b) knytter til tre ekstra Fe-seter og Fe³⁺-overføring fra FC [Ikke verifisert; søkesammendrag, https://research-portal.uea.ac.uk/en/publications/ferritin-iron-mineralisation-route-of-fesup3sup-transfer-from-the/]. Det er en uavhengig plausibilitetskontroll av metoden.
2. **Asn106 kler ingen av de beste rutene** (4,3–6,8 Å unna). Glu60 er 7,5–9,7 Å fra beste Fe→hulrom-rute og kler bare den snevreste (0,5 Å) ruten i 7URH (8 rutepunkter). Det gjør Glu60 til en mulig fanger i andre skall, ikke en rest som statisk kler hovedruten.
3. **Gropen fra Asn106-lommen til yttersiden** finnes i alle tre FTN-modeller med sondradius 0,9–1,25 Å, snevrest nær r = 54–56 Å og d3 = 24–25 Å. I FTN-1 er den smalere (0,9 mot 1,1–1,25 Å); forskjellen er innenfor usikkerheten. I FTN-2 med trans-rotamer (7URH, 8CU8-A) går billigste rute fra Fe til utsiden **gjennom** Asn106-lommen (sondradius 1,0–1,1 Å); med g−-rotamer (8CU8-B) og i 7USN og 3AJO går den andre veier (trefoldskanalen eller grensesnitt, 1,05–1,3 Å). Det er en antydning om rotamer-gating, ikke mer.
4. **Sensitivitet.** 3AJO: flaskehalsen Fe→hulrom er 1,05 Å med start < 3,5 Å fra metallet, men 1,65 Å med start < 5 Å. Forskjeller på ≈ 0,2–0,3 Å mellom modeller kan derfor ikke tolkes.

### 1.8 Konsekvens for «retning»
[Strukturoppslag + Hypotese] Statisk tilhører Asn106 verken innløpsruten (kanalutgang→FC) eller utgangsruten (FC→hulrom), men yttersiden av Fe: den kan være sjette ligand trans til His61 (FTN-2) eller et vann-/H-bond-sted, og den ligger innerst i en grop mot yttersiden. «Retningen» som kan testes, er derfor fire alternativer: utgang (H1), innløp (H2), FC-tuning (H3) og tilgang fra yttersiden (H4). To forbehold gjør at H1/H2 ikke kan avskrives: (i) bare ett Fe per underenhet er modellert (okk. 0,5–0,8), og diferrisk tilstand og karboksylatskift kan endre bildet; (ii) bildet er statisk. Spenningen mot forfatternes forslag er derfor bygd inn som eksplisitt falsifikasjonstest (porter K1–K6 i avsnitt 6).

---

## 2. Konkurrerende hypoteser

**Tabell 4.** Hypoteser, observabler og forventninger. «Sen/tidlig» refererer til N106V som følger villtype ved 2 s og avviker etter 10 s [Rapport I.1, I.9; Ikke verifisert; søkesammendrag av Mubarak et al. 2023, Biochemistry 62:1484–1496].

| ID | Hypotese (retning) | For (eksisterende data) | Mot | Diskriminerende observabel | Forventet for N106V/A/D/Q/L | Rang |
|---|---|---|---|---|---|---|
| H1 | Fe³⁺-utgang/relé FC→hulrom (forfatternes forslag) | N106V avviker sent | Asn106 på yttersiden (r +2–6 Å over Fe); 4,3–6,8 Å fra beste rute; ruten kles av His61/Glu57/Glu136; HuHF E61A (Glu57-ekvivalent) svekker Fe³⁺-overføring [Ikke verifisert; søkesammendrag] | Asn106-avstand til Fe(III)-posisjoner langs ruten; PMF-barriere WT vs N106V; ikke-additivitet med E57A/E136A | V/A/L: sen fase ned, tidlig uendret; D: ned; Q ≈ WT | lav (testes for å falsifiseres) |
| H2 | Fe²⁺-innløp/posisjonering mot FC | ND2 trans til His61 i 7URH | N106V uendret ved 2 s; innløpsruten kles av Glu131/Glu136/Lys132/Glu57/His61 | ΔG(Fe²⁺ til FC, sted A/B); tidligfasen | tidlig fase endret (observert: ikke endret) | lav |
| H3 | Andreskall/direkte ligand som stiller inn FC-geometri, Fe-affinitet og produktretensjon | Fe···N 2,42–2,50 Å (6/6, 7URH); 3,20 Å (8CU8-A); HuHF 3AJO har Mg-bundet vann 1,07 Å fra ND2-posisjonen (ikke i 7A6A med Na⁺); N106V er isosterisk | FTN-1 har også Asn106, men kontakten er 3,8 Å; tidlig fase uendret | Fe···Asn-kontaktfordeling og χ1; vann i ND2-posisjonen; ΔG(Fe-binding) (FEP); Fe³⁺-retensjon; peroxo-amplitude/-forfall | V/A/L: ≥ 1 vann i ND2-posisjonen (som HuHF), svekket binding/endret sen fase, 650 nm-forløp endret; D: sterkere Fe-binding; Q: delvis rest | **høyest** |
| H4 | O₂/vann/proton-tilgang og protonrelé via gropen fra yttersiden til Asn106-lommen | grop 0,9–1,25 Å, 16–20 Å lang, i alle tre FTN-modeller; ikke i HuHF; billigste Fe→utside-rute i FTN-2 (trans) går via lommen | N106V uendret ved 2 s, selv om O₂-reaksjonen skjer tidlig | sammenhengende vanntråd bulk→Asn106→Fe-bundet vann; vannresidenstid; O₂/Xe-implisitt ligandsampling; D₂O-isotopeffekt | V/L: vanntråd avbrutt/oppholdstid endret; D₂O-effekt endres; grop-varianter (F105A, I22/Y25) gir parallell effekt | moderat |
| H5 | Indirekte via kjernedannelse/mineralisering | N106V påvirker sen fase | Asn106 er 15–17 Å fra hulromsflaten | ingen direkte MD-observabel; via H1/H3 | – | ikke selvstendig |
| H6 | Dynamisk kobling til Lys104/Phe105/Glu108 (FTN-1/FTN-2-forskjellen) | FTN-1 kun g−; FTN-2 trans (+ g−); 104 binder N-terminalen til nabo | Phe105 berører ikke Asn106-sidekjeden direkte; N106V uendret tidlig mens 10×-forskjellen gjelder tidlig fase | χ1-populasjon og ΔG_rot; DCC/MI-nettverk; andreskall-bytter (F105A/K104R/E108A; A105F/R104K/A108E) | kan høyst forklare sene faser | moderat |
| H7 | Glu60 (FTN-1 Gly60; HuHF Glu64) som fanger/utgangsrest på hulromssiden | karboksylat 10,8–10,9 Å fra Fe, 7–10 Å fra beste rute, r = 39–42 Å; klynge med Glu57/Asp56/Glu64; FTN-2 = HuHF ≠ FTN-1 [hovedanalysen] | kler ikke beste statiske rute | Fe(II)/Fe(III)–Glu60-kontakter; PMF-dybde; G60E/E60G | ikke Asn106-spesifikk | moderat |

---

## 3. MD-kampanje: design

### 3.1 Modellstige og størrelser
**Tabell 5.** [Avledet + grovt anslag] Atomtall: ≈ 2,6–2,7 k atomer per underenhet med H (168 rester × ≈ 16); vann ≈ 0,10 atomer/Å³; 12 Å polstring; 150 mM NaCl. Hastigheter er grove anslag fra hukommelsen for én moderne GPU med 2–4 fs steg [Ikke verifisert; ± faktor 2].

| Nivå | Modell | Atomer (grovt) | Hastighet (grovt) | Bruk |
|---|---|---|---|---|
| L0 | QM-klynge: Fe + Glu23/Glu58/Glu103/His61/Gln137-modeller + 3–4 H₂O + Asn106-amid (100–150 atomer) | 0,1 k | – | A4 |
| L1 | FC-dimer: egen underenhet + nabo som gir N-terminal (Lys104-kontakt), svake Cα-restraints | ≈ 4–6 × 10⁴ | ≈ 300–600 ns/døgn | A5 |
| L2 | 3-folds-trimer (inneholder både kanalen og tre FC; d3 ≈ 19 Å) | ≈ 7 × 10⁴ | ≈ 250–500 ns/døgn | A6 (liten) |
| L3 | Delbur: trimer + omkringliggende underenheter (≈ 9–12), restraints på ytterkant | ≈ 1,2–2 × 10⁵ | ≈ 100–200 ns/døgn | A6, A8 |
| L4 | Hel 24-mer i kubisk boks (kant ≈ 160 Å) | ≈ 4 × 10⁵ (≈ 3 × 10⁵ i avkortet oktaeder) | ≈ 40–80 ns/døgn | A7 |

### 3.2 Kraftfelt, metallbehandling og protonering
- **Protein/vann:** et moderne all-atom proteinfelt (f.eks. ff19SB/ff14SB eller CHARMM36m) med et vannmodell som metallparametrene er utviklet for [Forslag]. 12-6-4-parametrene er rapportert for TIP3P, SPC/E, TIP4PEW og senere OPC3, OPC, TIP3P-FB, TIP4P-FB [Ikke verifisert; søkesammendrag, https://pubmed.ncbi.nlm.nih.gov/24659926/ og https://pmc.ncbi.nlm.nih.gov/articles/PMC3960013/].
- **Metallalternativer** (rangert etter hva som er rimelig å starte med):
  1. *Ikke-bundet 12-6-4-modell* (Li & Merz): enkel, lar ligander utveksle. Parametersett finnes for 16 toverdige og 18 treverdige ioner [Ikke verifisert; søkesammendrag, doi 10.1021/jp505875v]; om Fe²⁺/Fe³⁺ er blant dem, må kontrolleres i tilleggstabellene [Ikke verifisert].
  2. *Bundet modell* (MCPB.py-stil: QM-baserte bindinger/vinkler/ladninger) for FC-ligandene: stabil geometri, men låser koordinasjonen og hindrer karboksylatskift. MCPB.py er beskrevet som et verktøy for å bygge bundne modeller for metallholdige systemer [Ikke verifisert; søkesammendrag]; støtte for Fe-sentre må kontrolleres i dokumentasjonen [Ikke verifisert].
  3. *Kationisk dummy-atommodell*, *ladningsskalering* (ECC-type) og *polariserbare modeller* (AMOEBA/Drude): jeg kjenner ikke til validerte Fe(II)/Fe(III)-parametre for disse [Ikke verifisert]; kun som sensitivitetstest.
  4. *QM/MM eller ML/MM* for FC (A9): nødvendig for protonoverføring, ladningsoverføring og spinntilstander. Klassisk MD kan ikke beskrive Grotthuss-overføring; vanntrådkonnektivitet brukes som proxy.
  Anbefaling: kjør alltid minst to metallmodeller (1 og 2) og regn bare konklusjoner som robuste hvis de er like i begge (porten K2).
- **Fe³⁺ i vann ved pH 6,2 er sterkt hydrolysert** [Ikke verifisert; alminnelig uorganisk kjemi]. Fe(III) må derfor modelleres som et diferrisk μ-oksid/hydroksid-kompleks med fast sammensetning (bundet modell) eller i QM/MM, ikke som fritt Fe³⁺.
- **Protonering** (pH 6,2) [Forslag]: His61 med NE2–H (ND1 koordinerer); Glu23/Glu58/Glu103 som koordinerende karboksylater; ikke-koordinerende karboksylatklynge Asp56/Glu57/Glu60/Glu64 vurdert med PROPKA/APBS (prosjektets rørledning) og simulert både helt deprotonert og med ett proton delt mellom Glu60 og Glu64 (OE···OE 3,32 Å); senere eventuelt konstant-pH-MD.
- **Asn106-orientering og -amid:** et plant amid snur ikke i vanlig MD; start derfor **to separate sett** (som modellert og snudd; evt. med Gln19 snudd) og vekt etter A1/A4. **Start fra ett Fe:** (i) mono-Fe sted A + 2 H₂O som deponert; (ii) di-Fe(II) med bygget sted B (liganders posisjoner fra HuHF-diferrisk struktur eller QM-optimert klynge) og μ-H₂O/OH⁻; (iii) diferrisk Fe(III)₂(μ-O/OH) for utgangs-/sentilstand. Tilstand (ii) og (iii) er modeller, ikke eksperimentelle koordinater (D = 3–4).

### 3.3 Systemmatrise og minste meningsfulle delmengde
**Tabell 6.** Dimer (L1) om ikke annet er oppgitt; replikaer × lengde per system.

| # | System | Formål | Replikaer × lengde | Minimal delmengde |
|---|---|---|---|---|
| 1 | FTN-2 WT, apo, Asn106 som modellert | Asn106-dynamikk uten metall | 3 × 200 ns | ja |
| 2 | FTN-2 WT + Fe(II) sted A (+ 2 H₂O), Asn106 modellert **og** snudd | Fe···Asn-kontakt (H3) | 3 × 200 ns hver | ja |
| 3 | FTN-2 WT di-Fe(II) (A+B) | realistisk FC | 3 × 200 ns | valgfri |
| 4 | FTN-2 N106V (+ Fe) | isosterisk polar→apolar kontroll | 3 × 200 ns | ja |
| 5 | FTN-2 N106A, N106Q, N106D (+ Fe) | størrelse, lengde og ladning | 3 × 200 ns | senere |
| 6 | FTN-1 WT (+ Fe; 7USN) | art-kontroll (g−-rotamer) | 3 × 200 ns | ja |
| 7 | HuHF (3AJO; Fe i stedet for Mg) | Val + vann-referanse | 3 × 200 ns | ja |
| 8 | FTN-2 F105A, K104R, E108A (enkelt og tredobbel) | andreskall «som FTN-1» (H6) | 3 × 300 ns | senere |
| 9 | FTN-1 A105F, R104K, A108E (enkelt og tredobbel) | andreskall «som FTN-2» | 3 × 300 ns | senere |
| 10 | FTN-2 E60G og FTN-1 G60E (alene og kombinert med N106V/andreskall), delbur L3 | H7 | 3 × 300 ns | senere |
| 11 | Diferrisk Fe(III)₂ med/uten N106V, L2–L3 | utgangstilstand | per A8 | senere |

**Minimal delmengde:** rad 1, 2 (to orienteringer), 4, 6, 7 = 6 systemer × 3 replikaer × 100–200 ns ≈ 1,8–3,6 µs ≈ 5–20 GPU-døgn (grovt anslag).

### 3.4 Analyseplan (forhåndsregistrerte observabler)
- **O1:** χ1/χ2-fordelinger for Asn106 (trans/g−), amid-flip-hendelser, andel av tiden med Fe···N/O < 3,0 Å; Fe···O og Fe···N-avstander separat.
- **O2:** antall vann innen 3,2 Å av ND2-posisjonen (WT, N106V; HuHF-referanse: 1 vann) og vannets residenstid.
- **O3:** H-bondgraf rundt Asn106 (Glu23 OE2, Gln19 NE2, Glu58, Gln137, vann); andel frames med sammenhengende vanntråd (O···O ≤ 3,3 Å) fra bulk (r > 70 Å) til Asn106 og videre til Fe-bundet vann.
- **O4:** tunnel-/rutedeteksjon per frame (CAVER 3.0.3 på øyeblikksbilder hver 0,1–1 ns, evt. MDpocket/HOLE): andel frames med åpen grop (sondradius ≥ 1,2 Å) fra yttersiden til lommen, og vann/Xe/O₂-tetthet (implisitt ligandsampling).
- **O5:** Fe-koordinasjonstall og -avstander (Glu23, Glu58, Glu103, His61, Gln137), karboksylatskift (mono↔bidentat innen 1 ns), Fe-RMSF og forskyvning fra krystallposisjon.
- **O6:** Glu60–Fe-avstandsfordeling og kontaktandel med Fe på hulromssiden; Glu57/Glu136-kontakter (kalibrering mot litteraturen).
- **O7:** dynamisk kryss-korrelasjon, gjensidig informasjon og fellesskapsnettverk mellom Asn106, FC-ligander og 104/105/108; korteste vei og «betweenness».
- **O8:** frienergiprofil for χ1 (og χ2/amid-flip) med umbrella/metadynamikk, WT mot andreskall-bytter (H6).
- **Beslutningsterskel (forhåndsregistrert):** en forskjell WT mot variant teller bare hvis den er > 2 × standardavviket mellom replikaer og ≥ 20 % relativt (O2–O4) eller ≥ 1 kcal/mol (O8).

### 3.5 Forbedret sampling for «retning» (se A8)
- **CV:** stikoordinat s langs (a) kanalutgang E3→FC (≈ 20–27 Å langs rute, Tabell 3) og (b) FC→hulrom (≈ 12–20 Å), definert fra ruteanalysen og kontrollert mot Glu57/Glu136-kontakter. Metoder: umbrella sampling (40–60 vinduer × 20–50 ns), well-tempered metadynamikk eller string-metode med stikoordinat (PLUMED-stil), og weighted ensemble for fluks [Forslag]. Committor-analyse for eventuelle portrester (Asn106, Glu60).
- **Arter:** Fe²⁺ (12-6-4), 1–2 ioner i ruten (rapporten omtaler flerion-translokasjon [Rapport I.1]); Fe(III) som bundet diferrisk kompleks.
- **Fremover/bakover:** frie energiprofiler gir ΔG; barrierer og kinetikk fra PMF + Kramers-estimat. Sammenlign WT, N106V, G60E/E60G.
- **Ærlige grenser:** (i) tidsskala: Fe³⁺-frigjøring og mineralisering skjer på sekunder mot µs i MD; PMF gir bare barrierer; (ii) kraftfeltnøyaktighet for Fe²⁺/Fe³⁺ (feil på flere kcal/mol er realistisk [Ikke verifisert]); (iii) hydrolyse og ladningsoverføring ligger utenfor klassisk MD; (iv) PMF avhenger av forhåndsdefinert sti; (v) konvergens.

### 3.6 Valideringskroker mot eksisterende data
1. **N106V-kinetikk** [Rapport I.1, I.9]: simuleringen må ikke forutsi stor tidligfase-effekt (ΔΔG Fe-binding > 3 kcal/mol ville motsi «følger WT ved 2 s»); den skal heller peke på sen-fase-mekanismer.
2. **HuHF E61A** (Fe³⁺-overføring og mineralisering svekket, rask Fe²⁺-oksidasjon uendret) og tre ekstra Fe-seter med Glu61 som ligand i tidsoppløst krystallografi [Ikke verifisert; søkesammendrag av Bugg et al. 2026b; Angew. Chem. Int. Ed.]: tilsvarende FTN-2 E57A. De deponerte oppføringene (28KA, 28KC, 28LZ, 28KB, 28JY, 28JZ) lå ikke på speilet (404 i 20260101-snapshoten), så koordinatene er ikke sjekket.
3. **Behera & Theil E57/E136** [Rapport I.1]: Fe²⁺-/Fe³⁺-kontakt med Glu57/Glu136 i simuleringene og i ruteanalysen (bekreftet statisk).
4. **Rapportens egne størrelser** (trefoldsflaskehals 0,90 mot 0,61 Å, FTN-2 mot FTN-1 [Rapport I.9]): kontroll av at MD gjenskaper kanalgeometri før ioner legges til.
5. **Predict-then-test:** skriv forventede utfall for varianter (avsnitt 7) før simulering og forsøk.


---

## 4. Forslag A1–A12 (poengsatt)

Skala: D, M, R, T = 1–7 (høyere = lettere/bedre); G = snitt av D, M, R, T (uavrundet → rundet, 0,5 rundes opp); V = verdi 1–7; P = G(rundet) × V; fase 0 = dag 0–14 uten GPU og lab, 1 = uke 2–8, 2 = måneder med porter, 3 = høy risiko. Grunnforutsetninger: 1–4 GPU-er i noen uker; lab = samarbeid med lab som har uttrykk, anaerob håndtering og stoppet strøm; prosjektets rørledning finnes men ligger ikke i repoet. Tidsanslag er grove og ikke målt [Ikke verifisert]. Evidensmerker som i del 1.

**A1 – Tetthet og re-raffinering av Asn106/Fe-regionen (også Gln19 og Glu23)**
- *Spørsmål/hypotese:* Er Fe···ND2 2,44 Å i 7URH en reell nærkontakt, hvilket atom (O eller N) ligger der, og er Asn106 (og Gln19) snudd? Er Fe-okkupansen (0,8/0,5) og eventuelle Fe-topper (sted B) konsistente? Prøver H3 og forbereder MD-start.
- *Gjøres:* Hent strukturfaktorer fra speilet (`r7urhsf.ent.gz`, 257 733 refl.; `r7usnsf.ent.gz`, 366 557; bare F_meas, σ og status-kolonne, antatt fri-flagg; ingen kartkoeffisienter [Strukturoppslag]). Re-raffiner 7URH og 7USN i fire varianter: som deponert; Asn106 snudd; Asn106 + Gln19 snudd; med/uten Fe–ligand-restraints og fri Fe-okkupans (phenix.refine, Refmac5 eller PDB-REDO-lignende). Sammenlign R-free, mFo–DFc ved O/N-posisjonene og Fe, B-faktorer, H-bondmønster (Reduce/MolProbity med H). 8CU8: EMDB-kart og lokal modell–kart-tilpasning for de to konformerne 0,5/0,5 (kart ikke hentet; utenfor speilet). **Omfang:** Asn106, Gln19, Glu23, Fe-sete. Ringrestene Asn127/Gln130/Glu131 i 7USN dekkes av B13 i delanalyse B og dupliseres ikke.
- *Avgjør/falsifiserer:* Snudd modell med lavere R-free eller ryddigere differensekart og H-bondnett → Asn106 er O-donor (H3 styrkes; MD startes snudd). Ingen skille → begge orienteringer kjøres som separate MD-startsett. Fe flytter ≥ 0,4 Å eller kontakten forsvinner uten restraints → artefakt (H3 svekkes).
- *Forutsetninger:* SF finnes (bekreftet); raffineringsprogram på brukerens maskin (ikke installert her).
- *Ressurser (grovt):* 0,5–2 dager, laptop.
- *Risiko:* O (8 e) og N (7 e) er nær umulige å skille i tetthet, også ved 1,47 Å; Fe-okkupans korrelerer med B; sannsynlig utfall «ikke avgjort».
- *Følsomhet:* uten raffineringsprogram M = 3 (G −0,5); samarbeid med krystallograf gir T = 4 (G +0,25).
- **Poeng:** D = 6, M = 5, R = 7, T = 3 → G = 5,25 → **5**; V = 4 (nødvendig forutsetning for MD-protonering og H3-test); **P = 20**; fase 0.

**A2 – Statisk re-sjekk: amidorientering med H, H-bondgraf, vann- og hulromskart bak Fe (inkluderer hovedanalysens D4)**
- *Spørsmål/hypotese:* Hvilken orientering gir best H-bondnett når H-atomer og pKa for Glu-ligandene er med? Hvor ligger vann og hulrom bak Fe, og følger de resttypen ved posisjon 106 (Asn/Val/andre)? Er gropen mot yttersiden (sondradius 0,9–1,25 Å, Tabell 3) robust? Prøver H3 og H4.
- *Gjøres:* (1) Reduce/MolProbity-flips med H for 7URH (6 kjeder), 7USN (16), 8CU8 (to altlocs) og Gln19. (2) H-bondgraf rundt Asn106 og PROPKA/APBS for Glu23/Glu57/Glu60/Glu64 og His61. (3) **D4:** for alle H-lignende 24-mere i PDB (prosjektets 15 deponerte pluss motivsøk rundt posisjon 106): vann og hulrom innen 8 Å bak Fe, sortert etter resttype ved 106. (4) CAVER 3.0.3 (prosjektets rørledning) fra Asn106-lommen og Fe mot yttersiden og hulrommet, sondradius 0,7–1,4 Å, begge altlocs, med og uten H, flere radiesett; sammenlign med mine grove resultater. (5) Koordinasjonsvakanse som i `vacancy.py` (7URH A: 6-koordinert, ND2 trans til His61, 171°). Første motstykker: 3AJO (Mg-bundet vann 1,07 Å fra ND2-posisjonen) og 7A6A (Na⁺ i sted A; nærmeste vann 3,29 Å) gir ulikt svar (n = 2) [Strukturoppslag].
- *Avgjør/falsifiserer:* Gropen lukkes (< 0,7 Å) med H eller i ≥ 1 av 3 FTN-modeller → H4 svekkes. Vann i ND2-posisjonen ved Val/Ile/Leu og ligand ved Asn → H3 styrkes. Asn106 innen 4 Å fra en ruteåpning → H1/H2 ikke avskrevet.
- *Forutsetninger:* koordinater i hånden; CAVER i rørledningen; D4 krever PDB-søk (nettverk).
- *Ressurser:* timer–2 dager.
- *Risiko:* statisk; vann i X-ray er ufullstendig modellert; lavoppløselige 24-mere har få vann; sondevalg.
- *Følsomhet:* uten nettverk til PDB: D = 5 (G −0,25).
- **Poeng:** D = 6, M = 6, R = 7, T = 4 → G = 5,75 → **6**; V = 4 (styrker/svekker H3, H4 og H1; forutsetning for MD); **P = 24**; fase 0.

**A3 – Konservering og samvariasjon av posisjon 106 og gropen (MSA)**
- *Spørsmål/hypotese:* Er Asn106 (Val i HuHF; Val hos «de fleste andre arter» ifølge et søkesammendrag av Mubarak et al. 2023 [Ikke verifisert]) bevart sammen med Phe/Ala105, Lys/Arg104, Glu/Ala108, Ile/Val22, Tyr25, Gln82, Leu102 og Glu/Gly60? Samvarierer 106 med FC-ligandsettet eller med grop-restene (H3/H4/H6)?
- *Gjøres:* Hent ferritinsekvenser (UniProt/NCBI) og bruk prosjektets 15 deponerte 24-mere og 43 Mucorales-monomerer [Rapport]; MSA (MAFFT/HMMER), posisjonsfrekvenser, gjensidig informasjon eller DCA-lignende samvariasjon med fylogenetisk korreksjon; klassifiser etter bevart FC-ligandsett og H/L-type.
- *Avgjør/falsifiserer:* 106 = Asn bare der grop-restene er bevart → H4/H6 støttes; 106 uavhengig av alt → ingen støtte; Asn106 bare i nematode-FTN → art-spesifikk rolle.
- *Forutsetninger:* nettverk til sekvensdatabaser.
- *Ressurser:* timer–1 dag.
- *Risiko:* fylogenetisk bias, få strukturer; samvariasjon er bare suggestiv.
- *Følsomhet:* uten nettverk D = 3 (G −0,5).
- **Poeng:** D = 5, M = 7, R = 7, T = 4 → G = 5,75 → **6**; V = 3 (genererer hypoteser); **P = 18**; fase 0.

**A4 – QM-klynge (DFT) av Fe-setet med Asn106 i to orienteringer, Val og vann**
- *Spørsmål/hypotese:* Er amid-N på 2,44 Å fra Fe stabilt, eller bare amid-O? Hva koster erstatning av amidet med vann (N106V/A)? Gir Gln/Asp en sterkere sjette ligand? Prøver H3 og gir MD-parametre.
- *Gjøres:* Klynger på 100–150 atomer (Fe + Glu23, Glu57, Glu58, Glu103, His61, Gln137-modeller, 3–4 H₂O, Asn106-modell) med Cα-ankere fra 7URH A; Fe(II) høy-spinn (S = 2), i tillegg Fe(III) (S = 5/2) og diferrisk antiferromagnetisk tilstand; minst to funksjonaler pluss dispersjon og implisitt løsemiddel; relative energier, Fe–X-avstander, ladninger. xtb-forhåndsscreening kan gjøres CPU-lokalt.
- *Avgjør/falsifiserer:* N-donor ustabil (dissosierer eller > 15 kcal/mol over O-donor; terskel er et forslag) → H3 krever snudd amid. O-donor ved ≈ 2,2–2,4 Å med liten energigevinst mot vann → Asn106 er svak ligand eller tuner.
- *Forutsetninger:* QM-program på CPU-klynge; startgeometri fra 7URH (A1/A2 kan endre).
- *Ressurser:* ca. 30 modeller × timer–døgn på 16–32 kjerner (grovt).
- *Risiko:* spinntilstand, funksjonalavhengighet, klyngeartefakter; ikke direkte sammenlignbart med protein.
- *Følsomhet:* bare 4 CPU-er: R = 3 (G −0,5); HPC: R = 6 (G +0,25).
- **Poeng:** D = 6, M = 4, R = 5, T = 4 → G = 4,75 → **5**; V = 4; **P = 20**; fase 1 (xtb i fase 0).

**A5 – FC-dimer-MD (minimal): apo, mono-Fe(II), di-Fe(II); FTN-2 WT, N106V (+A/Q/D), FTN-1, HuHF**
- *Spørsmål/hypotese:* Holder Fe···Asn106-kontakten og trans-rotameren i WT? Setter N106V et vann i ND2-posisjonen som i HuHF? Reproduserer FTN-1 g−-rotameren? Finnes en sammenhengende vanntråd fra yttersiden til Asn106-lommen (H3, H4, H6)?
- *Gjøres:* L1-modell (Tabell 5): egen underenhet + nabo som gir N-terminalen mot Lys104; ≈ 4–6 × 10⁴ atomer; 150 mM NaCl; pH 6,2-protonering. Systemmatrise og minimal delmengde som i Tabell 6 (6 systemer × 3 replikaer × 100–200 ns); to metallmodeller (12-6-4 og bundet). Observabler O1–O7 forhåndsregistrert (avsnitt 3.4).
- *Avgjør/falsifiserer:* Forskjell WT–N106V > 2 σ(replikaer) og ≥ 20 % i O2–O4 → H3/H4 støttes; ingen forskjell i noen observabel → H3/H4 mister MD-støtte, ikke eskaler til A6–A8 for Asn106. Stor tidligfase-effekt av N106V (ΔΔG Fe-binding > 3 kcal/mol) motsier eksperiment → kraftfelt mistenkt (K4).
- *Forutsetninger:* A1/A2 for startorientering; A4 for parameterkontroll; 1 GPU.
- *Ressurser (grovt):* minimal 5–20 GPU-døgn; full matrise (8 systemer × 4 repl. × 300 ns ≈ 10 µs) ≈ 25–50 GPU-døgn.
- *Risiko:* metallmodellens stabilitet; plant amid snur ikke i MD; ett Fe per underenhet er modellert (sted B må bygges); 100–200 ns er kort for rotamer-statistikk.
- *Følsomhet:* uten GPU (4 CPU) R = 2 (G −0,75); 4 GPU-er R = 6 (G +0,25).
- **Poeng:** D = 4, M = 4, R = 5, T = 4 → G = 4,25 → **4**; V = 5; **P = 20**; fase 1.

**A6 – Trimer/delbur-MD med eksplisitt vann og ioner: Fe²⁺ i innløpsruten, grop-hydratisering, Glu60**
- *Spørsmål/hypotese:* Hvordan oppfører Fe²⁺ seg langs kanalutgang→FC (Glu131/Glu136/Lys132/Glu57/His61), og påvirker N106V eller G60E/E60G kontaktmønsteret? Er gropen åpen i dynamikk (H4)? Fanger Glu60 Fe på hulromssiden (H7)?
- *Gjøres:* L2–L3 (Tabell 5), ≈ 7 × 10⁴–2 × 10⁵ atomer, restraints på ytterkant; FTN-2 WT, N106V, FTN-1 WT, HuHF, FTN-2 E60G, FTN-1 G60E; 1–3 Fe²⁺ nær kanalutgangen; 3 repl. × 200–300 ns; O3–O6.
- *Avgjør/falsifiserer:* Glu57/Glu136-kontakt og rutefølging reproduseres (kalibrering); gropeåpning ≥ 20 % av frames i FTN-2 men ikke i N106V/HuHF → H4 støttes; Asn106 aldri innen 5 Å fra Fe-posisjoner langs ruten → H1/H2 svekkes.
- *Forutsetninger:* A5 bestått (port K2/K3); metallmodell valgt; 1–4 GPU-er.
- *Ressurser:* 6 systemer × 3 × 300 ns ≈ 5 µs ≈ 20–70 GPU-døgn (grovt).
- *Risiko:* spontan Fe²⁺-passasje er sjelden i ns–µs; kantrestraints påvirker dynamikk; kraftfeltet overbinder karboksylater.
- *Følsomhet:* uten GPU: R = 1 (G −1,0); 4 GPU-er: R = 4 (G +0,25).
- **Poeng:** D = 4, M = 4, R = 3, T = 4 → G = 3,75 → **4**; V = 5; **P = 20**; fase 2.

**A7 – Hel 24-mer i eksplisitt vann (FTN-2 WT, N106V, FTN-1, HuHF; apo og Fe-lastet)**
- *Spørsmål/hypotese:* Trengs hele buret (sammenhengende hydratisering, kooperativitet mellom trefold, firefold og FC) for å se H4-effekter?
- *Gjøres:* L4 (≈ 4 × 10⁵ atomer, kubisk boks ≈ 160 Å), 4 systemer × 3 repl. × 200 ns; kanal- og FC-observabler som i A5/A6.
- *Avgjør/falsifiserer:* Nye effekter som ikke finnes i A6 (f.eks. langdistansekobling mellom 3-fold og Asn106-lommen) → lønner seg; ellers ingen merverdi.
- *Forutsetninger:* A5/A6 viser effekt; 4 GPU-er i uker.
- *Ressurser:* ≈ 2,4 µs ≈ 20–80 GPU-døgn (grovt).
- *Risiko:* lav statistikk (ett bur per replika); tolkning av kollektive effekter; lagring.
- *Følsomhet:* uten GPU infeasibel (R = 1, G −0,5).
- **Poeng:** D = 4, M = 4, R = 3, T = 3 → G = 3,5 → **4**; V = 3; **P = 12**; fase 2.

**A8 – Forbedret sampling og «retning»: PMF for Fe²⁺-innløp (kanalutgang→FC) og Fe(III)-utgang (FC→hulrom), WT mot N106V og G60E/E60G**
- *Spørsmål/hypotese:* Endrer N106V barrieren i innløp eller utgang (H2/H1), eller bare FC-bindingen (H3)? Deler Glu60 ruten (H7)?
- *Gjøres:* Stikoordinat fra Tabell 3-rutene; umbrella sampling (40–60 vinduer × 20–50 ns), well-tempered metadynamikk eller string/weighted ensemble; Fe²⁺ (12-6-4), 1–2 ioner; Fe(III) som bundet diferrisk kompleks fast sammensetning; fremover/bakover, committor for Asn106 og Glu60 (avsnitt 3.5). Starter med bare Fe²⁺-innløp, WT og N106V.
- *Avgjør/falsifiserer:* **H1 falsifiseres** hvis |ΔΔG‡(N106V)| < 1 kcal/mol for Fe(III)-utgang og Asn106 ikke kommer innen 5 Å fra Fe-posisjoner langs ruten (K5); H2 på samme måte for innløp. ΔΔG‡ ≥ 2 kcal/mol med Asn106 i kontakt → H1/H2 stilles opp igjen.
- *Forutsetninger:* A5/A6 med stabil metallmodell; ruter fra A2; diferrisk startstruktur bygges (D = 3).
- *Ressurser:* per PMF ≈ 1,5 µs ≈ 10 GPU-døgn på L3; 6 PMF-er med replikat ≈ 100–200 GPU-døgn (grovt).
- *Risiko:* tidsskala (sek mot µs); Fe(III)-hydrolyse; kraftfeltfeil på flere kcal/mol [Ikke verifisert]; stiavhengighet; konvergens.
- *Følsomhet:* ≥ 8 GPU-er: R = 3 (G +0,25); bare Fe²⁺-minimalversjon: R = 3, D = 4 (G 3,5 → 4).
- **Poeng:** D = 3, M = 3, R = 2, T = 3 → G = 2,75 → **3**; V = 6 (eneste MD-forslag som direkte tar «retning»); **P = 18**; fase 2 (Fe²⁺) / 3 (Fe(III)).

**A9 – QM/MM eller ML/MM for FC: Asn106-ligandering, protonoverføring, karboksylatskift**
- *Spørsmål/hypotese:* Kan en vanntråd fra gropen levere proton til Fe-bundet vann/hydroksid (H4)? Hva er Asn106-bidraget til spinn og ladning i di-Fe(II)/di-Fe(III)?
- *Gjøres:* QM-region 80–120 atomer (som A4) i MM-miljø fra A5; ps–ns-simuleringer med metadynamikk på proton- og Fe–Asn-koordinater; ML-potensial fra DFT-data som alternativ.
- *Avgjør/falsifiserer:* Protonoverføring via gropen med barriere < ca. 10 kcal/mol (terskel er et forslag) og N106V som blokkerer → H4 støttes.
- *Forutsetninger:* A4 og A5 ferdige; QM/MM-kompetanse.
- *Ressurser:* uker–måneder på CPU-klynge og GPU (grovt).
- *Risiko:* forskningsfront; spinntilstander; statistikk.
- *Følsomhet:* HPC og QM/MM-kompetanse: R = 3, M = 3 (G +0,5).
- **Poeng:** D = 3, M = 2, R = 2, T = 3 → G = 2,5 → **3**; V = 5; **P = 15**; fase 3.

**A10 – Alkymisk frienergi (FEP/TI) av N106X og andreskall-bytter: Fe-affinitet og rotamer**
- *Spørsmål/hypotese:* Hvor mye endrer N106V/A/Q/D (og F105A, K104R, E108A; A105F, R104K, A108E) Fe(II)-bindingen i sted A (ΔΔG_bind) og rotamerbalansen trans/g− (ΔΔG_rot)? Forklarer andreskall-bytter FTN-1/FTN-2-rotameren (H6)?
- *Gjøres:* L1-modell, 12–21 λ-vinduer × 5–20 ns × 3 repl. for to ledd (med og uten Fe); ladningsendrende bytte (N→D) med korreksjon eller utelatt; χ1-umbrella/metadynamikk for ΔΔG_rot.
- *Avgjør/falsifiserer:* |ΔΔG_bind| ≥ 2 kcal/mol for N106V → direkte ligand (H3); ≈ 0 → bare vannformidlet. Andreskall-bytte som forskyver ΔG_rot med ≥ 1 kcal/mol → H6.
- *Forutsetninger:* A5-modell; A4 for validering av metallmodell.
- *Ressurser:* 5 mutasjoner × 2 ledd × 15 λ × 10 ns × 3 repl. ≈ 4,5 µs ≈ 10–20 GPU-døgn (grovt).
- *Risiko:* feil på 2 kcal/mol er vanlig [Ikke verifisert]; metallparametre; alkymi med metall er krevende.
- *Følsomhet:* uten GPU R = 1 (G −0,75).
- **Poeng:** D = 4, M = 3, R = 4, T = 3 → G = 3,5 → **4**; V = 5; **P = 20**; fase 2.

**A11 – Kinetikk med Asn106-serie, andreskall-varianter og utgangsrute-kontroller (lab)**
- *Spørsmål/hypotese:* Skiller mønsteret av effekter H1 (utgang), H3 (FC-tuning), H4 (tilgang/proton) og H6/H7?
- *Gjøres:* FTN-2: N106V (gjenta), N106A/D/Q/L; F105A, K104R, E108A (enkelt og tredobbel); FTN-1: N106V (artskontroll: g−-rotamer, Fe···N 3,8 Å), A105F, R104K, A108E; G60E (FTN-1) og E60G (FTN-2); positive utgangsrute-kontroller E57A og E136A. Stoppet strøm A310 under Mubaraks betingelser (50 mM MES pH 6,2, 150 mM NaCl, 20 °C, 2 µM protein, 48 Fe²⁺/skall [Rapport I.9]) og flere jernbelastninger og pH; diferrisk peroksid ≈ 650 nm i første 0,01–10 s [Ikke verifisert; bølgelengde fra hukommelsen]; O₂-elektrode (Fe²⁺:O₂ mot belastning); protonfrigjøring; D₂O-isotopeffekt; anaerob Fe²⁺-titrering (ITC/UV) og eventuelt Mössbauer for Fe-binding.
- *Avgjør/falsifiserer:* Forventningsmønster i avsnitt 5 og 7: N106V endrer bare sen A310 og ikke 650 nm, og E57A/E136A gir langt større effekt og er ikke additive → H1 (men Asn106 ligger ikke på ruten; dermed mistenkt avledet effekt). 650 nm-forløp eller Fe-affinitet endret → H3. D₂O-/pH-avhengig sen effekt eller grop-variant som etterligner → H4.
- *Forutsetninger:* varianter finnes ikke (N106V finnes hos Mubarak-gruppa); samarbeid med lab (eksisterende rådata og tilleggsmateriale [Rapport III.3, 7]).
- *Ressurser:* uker–måneder for kloning, uttrykk, rensing og kinetikk (grovt).
- *Risiko:* proteinstabilitet, spor av O₂, flerfasefit er tvetydig, sammenlignbarhet med eksisterende data.
- *Følsomhet:* uten lab D = 1, R = 1 (G −1,25); variantene ferdig hos samarbeidspartner D = 5 (G +0,75); egen lab R = 5 (G +0,25).
- **Poeng:** D = 2, M = 5, R = 4, T = 6 → G = 4,25 → **4**; V = 7 (diskriminerer H1/H3/H4/H6/H7); **P = 28**; fase 1.

**A12 – Tidsoppløst/utfrosset krystallografi av FTN-2 N106V og WT (Fe²⁺-bløt, O₂-puls)**
- *Spørsmål/hypotese:* Hvor sitter Fe i tidsserien (sted A/B, ekstra seter), og endrer N106V Asn106-orienteringen, vannet i ND2-posisjonen eller Fe-fordelingen mot hulromssiden (H1, H3)?
- *Gjøres:* Anaerobe krystaller (7URH-betingelser [Ikke verifisert]), Fe²⁺-bløt, O₂-eksponering på tidspunkter; anomal Fe-spredning til å lokalisere Fe; WT og N106V. Tilsvarende fremgangsmåte er rapportert for HuHF med tre ekstra Fe-seter (Glu61 som ligand) [Ikke verifisert; søkesammendrag av Bugg et al. 2026b]; koordinatene lå ikke på speilet.
- *Avgjør/falsifiserer:* N106V flytter Fe-fordelingen mot sted B/hulromssiden eller endrer ND2-vann → H1/H3; ingen endring → Asn106 spiller ikke i krystallinsk Fe-fordeling.
- *Forutsetninger:* krystaller av N106V; synkrotrontid; utfyller A11.
- *Ressurser:* måneder, strålestid (grovt).
- *Risiko:* krystallkontakter (Lys104-kontakt til nabo) endrer dynamikk; delvis okkupans; strålingsskade reduserer Fe(III).
- *Følsomhet:* tilgang via samarbeid R = 3 (G +0,5); uten krystaller infeasibel.
- **Poeng:** D = 1, M = 3, R = 1, T = 5 → G = 2,5 → **3**; V = 6; **P = 18**; fase 3.

### Poengtabell

| ID | Kortnavn | D | M | R | T | G uavr. → rundet | V | P (G rundet × V) | P (uavr.) | Fase |
|---|---|---|---|---|---|---|---|---|---|---|
| A1 | Tetthet/re-raffinering Asn106, Gln19, Glu23, Fe | 6 | 5 | 7 | 3 | 5,25 → 5 | 4 | 20 | 21,0 | 0 |
| A2 | Statisk re-sjekk: flip med H, H-bondgraf, vann/hulrom (D4), CAVER | 6 | 6 | 7 | 4 | 5,75 → 6 | 4 | 24 | 23,0 | 0 |
| A3 | Konservering/samvariasjon (MSA) | 5 | 7 | 7 | 4 | 5,75 → 6 | 3 | 18 | 17,3 | 0 |
| A4 | QM-klynge (DFT) | 6 | 4 | 5 | 4 | 4,75 → 5 | 4 | 20 | 19,0 | 1 |
| A5 | FC-dimer-MD (minimal) | 4 | 4 | 5 | 4 | 4,25 → 4 | 5 | 20 | 21,3 | 1 |
| A6 | Trimer/delbur-MD | 4 | 4 | 3 | 4 | 3,75 → 4 | 5 | 20 | 18,8 | 2 |
| A7 | Hel 24-mer | 4 | 4 | 3 | 3 | 3,5 → 4 | 3 | 12 | 10,5 | 2 |
| A8 | Forbedret sampling (PMF, retning) | 3 | 3 | 2 | 3 | 2,75 → 3 | 6 | 18 | 16,5 | 2–3 |
| A9 | QM/MM–ML/MM | 3 | 2 | 2 | 3 | 2,5 → 3 | 5 | 15 | 12,5 | 3 |
| A10 | FEP/TI N106X og andreskall | 4 | 3 | 4 | 3 | 3,5 → 4 | 5 | 20 | 17,5 | 2 |
| A11 | Kinetikk, Asn106-serie og kontroller | 2 | 5 | 4 | 6 | 4,25 → 4 | 7 | 28 | 29,8 | 1 |
| A12 | Tidsoppløst krystallografi N106V | 1 | 3 | 1 | 5 | 2,5 → 3 | 6 | 18 | 15,0 | 3 |

Rangering etter P (rundet; uavrundet rekkefølge i parentes): A11 (1), A2 (2), A1, A4, A5 med P = 20 (A5 og A1 foran A4 uavrundet), deretter A6, A10 (20), A3, A8, A12 (18).


---

## 5. Beslutningsmatrise: hypoteser × observabler

**Lesning.** Kolonnene er hypotesene i Tabell 4 (H5 er ikke selvstendig og utelatt). `+` = hypotesen forutsier en målbar forskjell villtype–variant, eller observasjonen peker mot den; `0` = forutsier ingen; `(+)` = bare via en indirekte vei; `–`/`(–)` = observasjonen motsier hypotesen (sterkt/svakt). Parentes i observabelen: forslag og fase. Matrisen er et [Forslag] bygget på Tabell 4, ikke på nye data. Rad 1–2 er kjente: N106V følger villtype ved 2 s og avviker etter 10 s [Rapport I.9; Ikke verifisert; søkesammendrag av Mubarak et al. 2023]. **Fortegn og størrelse på avviket er ikke oppgitt i rapporten** og må leses av primærdata (dag 0–7).

| # | Observabel (forslag; fase) | H1 utgang | H2 innløp | H3 FC-tuning | H4 grop/proton | H6 andreskall | H7 Glu60 |
|---|---|---|---|---|---|---|---|
| 1 | Kjent: N106V = villtype ved 2 s | 0 | – | (–) | (–) | 0 | 0 |
| 2 | Kjent: N106V avviker etter 10 s | + | 0 | + | (+) | (+) | 0 |
| 3 | Amid-atom ≤ 2,6 Å fra Fe overlever re-raffinering; O-donor foretrukket (A1, A2; 0) | 0 | 0 | + | 0 | 0 | 0 |
| 4 | Vann i ND2-posisjonen ved Val/Ile/Leu når sted A har metall (A2/D4; 0) | 0 | 0 | + | (+) | 0 | 0 |
| 5 | Gropen (sonde ≥ 0,9 Å) åpen i alle FTN-modeller, lukket i HuHF (A2; 0) | 0 | 0 | 0 | + | (+) | 0 |
| 6 | Fe···Asn-kontakt/Fe-koordinasjon skiller villtype og N106V i MD (A5; 1) | 0 | 0 | + | 0 | (+) | 0 |
| 7 | Vanntråd bulk→Asn106-lomme→Fe-vann brutt i N106V (A5, A6; 1–2) | 0 | 0 | (+) | + | (+) | 0 |
| 8 | ΔΔG_bind(Fe²⁺) for N106V ≥ 2 kcal/mol (A10; 2); > 3 motsier rad 1 (K4) | 0 | (+) | + | 0 | 0 | 0 |
| 9 | Fe(III)-utgang: ΔΔG‡(N106V) ≥ 2 kcal/mol og Asn106 innen 5 Å fra komplekset (A8; 2–3) | + | 0 | 0 | 0 | 0 | 0 |
| 10 | Fe²⁺-innløp: ΔΔG‡(N106V) ≥ 2 kcal/mol (A8; 2) | 0 | + | 0 | 0 | 0 | 0 |
| 11 | G60E/E60G flytter Glu60–Fe-kontakt og PMF-brønn på hulromssiden (A6, A8; 2) | (+) | 0 | 0 | 0 | 0 | + |
| 12 | χ1-fri energi trans/g− skifter ≥ 1 kcal/mol med andreskall-bytter (A10, O8; 2) | 0 | 0 | (+) | 0 | + | 0 |
| 13 | Peroksidamplitude/-forfall (≈ 650 nm) og Fe-affinitet endret i N106V (A11; 1) | 0 | (+) | + | (+) | (+) | 0 |
| 14 | D₂O-/pH-avhengig sen effekt; grop-variant (F105A, I22V) etterligner N106V (A11; 1) | 0 | 0 | 0 | + | (+) | 0 |
| 15 | N106V gir ingen ekstra effekt oppå E57A/E136A, «samme steg» (A11; 1) | + | 0 | (+) | 0 | 0 | 0 |
| 16 | N106X-rekke: D tydelig ≠ villtype, V≈A≈L, Q nær villtype (A11; 1) | 0 | 0 | + | (+) | 0 | 0 |
| 17 | N106V har < 50 % av effekten i FTN-1 (g−, Fe···N 3,8 Å) mot FTN-2 (A11; 1) | – | 0 | + | 0 | + | 0 |
| 18 | G60E (FTN-1) øker og E60G (FTN-2) senker A310-hastigheten (A11; 1) | (+) | 0 | 0 | 0 | 0 | + |

**Subjektiv prior** for at hypotesen er hovedforklaringen på N106V-avviket: H3 0,30; H1 0,15; H4 0,15; H6 0,10; H7 0,05; H2 0,03; indirekte/uforklart (H5, artefakt) 0,22 [Forslag; subjektive sannsynligheter, ikke kalibrert]. H1 er satt lavere enn forfatternes forslag gir inntrykk av fordi Asn106 ligger 4,3–6,8 Å fra de beste statiske rutene [Strukturoppslag, del 1.7]; statikk utelukker likevel ikke en dynamisk portrolle, derfor 0,15 og ikke lavere.

**Mønstre (M1–M6).**
- **M1, H3:** rad 3, 4, 6, 8, 13 og 17 samlet → H3 hovedforklaring; neste: A9 og Fe-bindingsmålinger (ITC/Mössbauer).
- **M2, H1:** rad 9 og 15 uten rad 3/4/6/13 → utgangsrelé; Asn106s avstand til ruten må da forklares (dynamisk portrest, eller rute via lommen i trans-rotameren, jf. Tabell 3).
- **M3, H4:** rad 5, 7 og 14 → grop/proton; neste: ligandsampling (O₂/Xe-lignende), D₂O, grop-mutanter.
- **M4, H6:** rad 12 og 17, pluss epistase andreskall × N106V, uten endring i rad 3/4 → Asn106 er rapportør for andreskallet.
- **M5, H7:** rad 11 og 18 uten Asn106-effekt → Glu60 bidrar uavhengig til 10×-forskjellen (blokk C1, del 7).
- **M6, ingen:** ingen rad over terskel i MD (K3) og flat N106X-serie → effekten er indirekte eller utenfor modellene; stopp Asn106-MD, gå til A12/A3.

Ved konflikt veier forsøk tyngre enn MD; MD genererer hypoteser og velger varianter.

---

## 6. Porter, rekkefølge og dag 0–7

**Porter** (terskler er [Forslag]; MD-størrelser er grove).

| Port | Når | Bestått hvis | Stopp og handling |
|---|---|---|---|
| K1 | etter A1, A2, A4-xtb (dag 0–14) | Amid-atom ≤ 2,6 Å fra Fe overlever re-raffinering uten Fe–Asn-restraint (skift < 0,4 Å) i ≥ 5/6 kjeder, og xtb/DFT-klynge gir stabil Fe–O/N 2,1–2,6 Å i minst én orientering | Kontakten forsvinner eller begge orienteringer dissosierer → dropp «Asn106 som ligand»; H3 omformuleres til andreskall/vannformidlet; MD uten Fe–Asn-antakelse. **Uavgjort (mest sannsynlig, PA2) er ikke stopp:** begge orienteringer kjøres som egne startsett |
| K2 | før A5-produksjon (uke 1–3) | (a) Fe²⁺ i vann: CN = 6, Fe–O 2,1 ± 0,1 Å (felles med delanalyse Bs G0); (b) FC-dimer i begge metallmodeller (12-6-4 og bundet): Fe beholder Glu23-, Glu58- og His61-kontakt i ≥ 2 av 3 replikater × 100 ns, Cα-RMSD-plateau < 2 Å, Fe < 1 Å fra krystallposisjonen | ≥ 2 av 3 replikater mister koordinasjonen → ett reparasjonsforsøk (parametre/restraints, ikke tuning mot ønsket Asn-kontakt); ellers bare bundet modell og Fe···Asn-resultater merkes «modellavhengige». Feiler begge → ingen Fe-lastede konklusjoner; kjør apo og grop-hydratisering (H4), gå til A4/A9 |
| K3 | etter A5 (uke 3–6) | ≥ 1 av O1–O5 skiller villtype og N106V med > 2σ og ≥ 20 % i begge metallmodeller, og første/andre halvdel av banene stemmer innen 1σ | Ingen observabel → ikke eskalér A6–A8 for Asn106 (H3/H4 mister MD-støtte); behold G60E/E60G (A6) og Fe²⁺-minimal A8; flytt ressurser til A11 og A4/A9. A7 starter ikke uten K3 |
| K4 | parallelt med A5/A10 (uke 3–8) | N106V gir ΔΔG_bind(Fe²⁺) < 3 kcal/mol og ingen kollaps av Fe-bindingen, slik at tidligfasen kan følge villtype [Rapport I.9] | Brudd → kraftfelt/metallmodell mistenkt; Fe–Asn-energier brukes ikke kvantitativt; rekalibrer mot A4; ingen H3-konklusjon fra modellen |
| K5 | etter A8 Fe(III)-utgang (uke 8+) | Gyldig bare hvis E57A og E136A gir ≥ 2 kcal/mol høyere barriere (ellers ser oppsettet ikke rutefølging) | **H1 falsifisert i MD** hvis \|ΔΔG‡(N106V)\| < 1 kcal/mol og Asn106 (tungatom) er innen 5 Å fra Fe-komplekset i < 10 % av ruteposisjonene > 4 Å fra sted A. H1 gjenåpnes hvis ΔΔG‡ ≥ 2 kcal/mol med Asn106-kontakt → lab-rad 15 og 17 |
| K6 | før fase 2 og før hver ny PMF | Målt ns/dag på 1 GPU for L1 og L3 (Tabell 5 er ikke verifisert) gir ≤ 4 GPU-uker per PMF og ≤ 8 per hypotese; `predictions_A_v0` er låst; minst ett A11-sett er i gang | Over budsjett → Fe²⁺-minimal (1D, villtype og N106V, L2) eller utsett. Ingen fase 2 uten K2 og K3 |

**Anbefalt rekkefølge.**
- **Fase 0 (dag 0–14, CPU, ingen lab):** A2 → A1 → A3, A4-xtb, bygg MD-inn; K1.
- **Fase 1 (uke 2–8):** A11 først (høyest P = 28, uavhengig av MD; kloning har lang ledetid, så start uke 0–2), A4 (DFT), A5-minimal med K2 → K3 og K4.
- **Fase 2 (måneder, bare etter K3 og K6):** A10, A6 (med G60E/E60G), A8 Fe²⁺-minimal; A7 bare hvis A6 viser langdistanseeffekt.
- **Fase 3 (høy risiko):** A8 Fe(III)-utgang (K5), A9, A12.
- **Samlet avbruddskriterium for Asn106-MD:** K1 uten kontakt, K3 uten effekt og flat N106X-serie (M6) → stopp MD for Asn106; A11, G60E/E60G og A12 kan fortsette.
- **Minimum levedyktig (≤ 3 uker, 1 GPU):** dag 0–7 under; uke 2–3: K2 og første A5-kjøringer (6 systemer × 3 × 100 ns ≈ 1,8 µs, grovt); K3 rundt uke 5. K2 deler bygge- og kraftfeltarbeid med delanalyse Bs G0/G1.

**Dag 0–7 uten GPU og lab.**
1. **A2 (dag 1–3):** Reduce/MolProbity-flips med H (7URH, 7USN, 8CU8 begge altlocs, Gln19); PROPKA/APBS for Glu23/57/60/64 og His61; **D4:** vann og hulrom bak Fe sortert etter rest 106 i alle HuHF-lignende oppføringer, med 3AJO (Mg) og 7A6A (Na⁺) som første motstykker; CAVER 0,7–1,4 Å med og uten H.
2. **A1 (dag 1–4):** re-raffiner 7URH og 7USN (SF hentet) i fire varianter; avgrens mot delanalyse Bs B13.
3. **A3 (dag 2–3):** MSA for posisjon 106 og gropen.
4. **A4-xtb (dag 3–7, 4 CPU):** Fe(II)-klynge med Asn106 O-/N-orientert, Val og vann; bare til å sortere startgeometrier [Ikke verifisert; xtb-nøyaktighet for høy-spinn Fe].
5. **MD-inn (dag 2–7):** L1-dimerer for 7URH, 7USN, 3AJO (Fe i stedet for Mg) og 8CU8; to Asn106-orienteringer; pH 6,2-protonering; metallparametre; Fe²⁺ i vann (216 vannmolekyler, CPU) for K2a, samkjørt med delanalyse B.
6. **Lås `predictions_A_v0` (dag 1)** (del 7) og terskler (3.4).
7. **Lab (dag 1–2):** be om N106V-progresjonskurver (fortegn, størrelse), N106X-serie og stoppet-strøm-kapasitet; start kloning tidlig.
8. **Litteratur (dag 1–7):** Mubarak 2023 fulltekst og SI (ikke åpnet), Li & Merz-tilleggstabell (Fe²⁺/Fe³⁺ med?), MCPB.py-støtte for Fe, Bugg 2026b, Behera & Theil 2014.

---

## 7. Varianter og forhåndsregistrerte prediksjoner

Blokk C erstatter delanalyse Bs rad «C FC-nær». Y128F, E135D og H139K (≤ 12 Å fra Fe) hører til delanalyse Bs blokker A1 og X og tas ikke med. Asn106 er Asn i begge proteinene og er ikke en blokkforskjell; N106X er en egen faktor. Avstand = CB–Fe, 7URH kjede A [Strukturoppslag, `block_dist.py`].

| Blokk | Posisjoner (FTN-1 → FTN-2) | Avstand til Fe (Å) | Begrunnelse og prior |
|---|---|---|---|
| C1 Glu60 | G60E | 8,5 (karboksylat 10–11) | H7; FTN-2 = HuHF ≠ FTN-1 [hovedanalysen]; klynge med Glu57/Asp56/Glu64; 7–10 Å fra beste rute; prior lav–middels |
| C2 grop | V22I, A105F | 7,7; 9,9 | H4/H6; kler gropen mot yttersiden (Tabell 3); prior middels |
| C3 grensesnitt | R104K, A108E | 11,4; 11,8 | H6; Lys104 binder nabo-N-terminalen; Glu108···Lys112 3,19 Å; prior lav |
| C4 Asn106 | N106V/A/L/Q/D i FTN-2; N106V i FTN-1 | ND2···Fe 2,44 (FTN-2); 3,8 (FTN-1) | H1/H3/H4; N106V har kjent sen effekt; prior høy |
| C5 alle fem | C1 + C2 + C3 (revers i FTN-2) | ≤ 12 | testes 2×2 med delanalyse Bs A0 (N127D, Q130E) |
| Kontroll | E57A, E136A (± N106V) | E57 7,0 | positive utgangskontroller [Rapport I.9, Behera & Theil] |

**Design.** Revers i FTN-2 (I22V, E60G, K104R, F105A, E108A) og fremover i FTN-1 (V22I, G60E, R104K, A105F, A108E). *MD-skjerm (ca. 14 L1-systemer × 3 × 200 ns ≈ 8 µs, grovt 20–30 GPU-døgn [Ikke verifisert]):* FTN-2-bakgrunn: fem enkeltbytter, C2- og C3-par, C5, N106A/L/Q/D; FTN-1: G60E og C5. En 2⁵⁻¹ = 16-kjøringers faktoriell (som delanalyse B) først etter K3. *Lab, nivå 1 (≈ 13 nye konstrukter):* FTN-2 N106A/L/Q/D, E60G, F105A, K104R+E108A, E57A, E136A, N106V+E57A; FTN-1 N106V, G60E, C5. *Nivå 2:* 2×2 A0 × C5 i begge bakgrunner (8 konstrukter) sammen med delanalyse B.

**Prediksjoner** [Forslag; subjektive sannsynligheter, ikke kalibrert]. Låst 2026-12-18 før noen MD eller nye forsøk; endringer føres som daterte tillegg. PA-IDene er atskilt fra delanalyse Bs P1–P6.

| ID | Prediksjon (terskel) | p | Test |
|---|---|---|---|
| PA0 | Kontrollpunkt, ikke ekte prediksjon: N106V gir langsommere sen fase (lavere A310 etter 10 s) enn villtype; fortegnet leses av primærdata før andre rader brukes | 0,7 | dag 0–7 |
| PA1 | Et terminalt amid-atom (O eller N) er ≤ 2,6 Å fra Fe etter re-raffinering uten Fe–Asn-restraint i ≥ 5 av 6 kjeder av 7URH | 0,75 | A1 |
| PA2 | Tetthet og R-free skiller O fra N entydig (ΔR-free ≥ 0,2 prosentpoeng og differansetopp ≥ 3σ i ≥ 4 av 6 kjeder); ellers «ikke avgjort» | 0,15 | A1 |
| PA3 | Vann innen 1,5 Å fra ND2-posisjonen finnes i ≥ 50 % av HuHF-lignende oppføringer med toverdig metall i sted A og apolar rest ved 106 (3AJO ja; 7A6A med Na⁺ nei, n = 2) | 0,5 | A2/D4 |
| PA4 | Gropen (sonde ≥ 0,9 Å) er åpen i alle FTN-modeller (begge altlocs, med H) og lukket i ≥ 3 av 4 HuHF-modeller | 0,5 | A2 |
| PA5 | Snudd startsett (OD1 mot Fe): Fe···O ≤ 3,0 Å i ≥ 50 % av framene i begge metallmodeller. Modellert startsett (ND2 mot Fe): Fe···N ≤ 3,0 Å i ≥ 50 % | 0,7; 0,35 | A5, K1 |
| PA6 | FTN-2 villtype holder trans-rotameren (≥ 70 % av tiden i 3/3 replikater × 200 ns) og FTN-1 holder g− | 0,65 | A5 |
| PA7 | N106V (Fe-lastet): ≥ 1 vann innen 3,2 Å fra Asn106-ND2-posisjonen i ≥ 50 % av framene | 0,6 | A5 |
| PA8 | \|ΔΔG_bind(Fe²⁺, sted A)\| for N106V < 2 kcal/mol; N106D binder ≥ 2 kcal/mol sterkere | 0,65; 0,6 | A10 |
| PA9 | Asn106-tungatom er innen 5 Å fra Fe-komplekset i < 10 % av ruteposisjonene > 4 Å fra sted A (Fe(III)-utgang) | 0,65 | A8, K5 |
| PA10 | \|ΔΔG‡(N106V)\| < 1 kcal/mol for Fe(III)-utgang, gitt at E57A/E136A gir ≥ 2 kcal/mol | 0,5 | A8, K5 |
| PA11 | E60G senker brønnen som fanger Fe på hulromssiden med ≥ 1 kcal/mol | 0,4 | A8 |
| PA12 | N106V har < 50 % av effekten på A310 ved 10 s i FTN-1 sammenlignet med FTN-2 (relativt til egen villtype) | 0,6 | A11 |
| PA13 | N106A og N106L avviker i samme retning som N106V; N106Q ligger nærmere villtype enn N106V; N106D har ≥ 20 % effekt allerede ved 2 s | 0,7; 0,55; 0,45 | A11 |
| PA14 | E57A og E136A gir ≥ 2× større avvik etter 10 s enn N106V; N106V oppå E57A gir < 30 % ekstra endring | 0,7; 0,5 | A11 |
| PA15 | G60E eller E60G endrer A310 ved 10 s med ≥ 20 %; K104R+F105A+E108A i FTN-2 senker tidlig rate ≥ 2×; C5 alene i FTN-1 gir ≥ 3× raskere A310 ved 2 s | 0,4; 0,15; 0,15 | A11 |
| PA16 | A0 + C5 i FTN-1 gir ≥ 5× raskere A310 ved 2 s enn FTN-1 villtype | 0,3 | A11, delanalyse B P1 |

10×-forskjellen er trolig sammensatt: tidligfasen styres av innpassasje og binding, og N106V (i skallet) endrer ikke tidligfasen, så PA15 og PA16 er satt lavt [Avledet].

---

## 8. Hva jeg ikke kunne verifisere

- **Primærkilder ikke åpnet.** Mubarak et al. 2023 (Biochemistry 62:1484–1496): kun søkesammendrag og rapportens gjengivelse; vertsnavnet minerva-access.unimelb.edu.au ga ENOTFOUND og ble ikke forsøkt på nytt. Ukjent: fortegn og størrelse på N106V-avviket, om flere jernbelastninger er målt, og påstanden «Val hos de fleste andre arter». Oppløsningene i søkesammendraget (1,84/1,47/1,88 Å) stemmer ikke med mmCIF-hodene for 7USN (1,79 Å) og 8CU8 (1,91 Å); uløst. Bugg et al. 2026b: kun søkesammendrag; 28KA, 28KC, 28LZ, 28KB, 28JY, 28JZ ga 404 på speilet.
- **Tetthet:** SF for 7URH/7USN har bare F_meas, σ og status-kolonne (antatt fri-flagg), ingen kartkoeffisienter; ingen re-raffinering og ingen Reduce/MolProbity-kjøring; 8CU8-kartet (EMDB) ikke hentet. Amidorienteringen er **uavgjort**; flip-heuristikken er grov og uten H.
- **Statisk ruteanalyse:** uten H, grove vdW-radier, ±0,3 Å, altlocs hver for seg; følsom for startområde (3AJO 1,05 mot 1,65 Å); gropen (0,9–1,25 Å) ligger nær oppløsningsgrensen; «ingen grop i HuHF» er bare testet i 3AJO (≥ 1,0 Å). «Utsiden» er definert som r ≥ 71 Å.
- **Kjedeidentitet:** i 8CU8 er de 24 kjedene identiske kopier (Cα-RMSD ≤ 0,015 Å) rundt Asn106, Fe og Gln19/Glu23, men ikke ved trefold-ringen (rest 125–133: 0,0–1,0 Å, median 0,94 Å) [Strukturoppslag, `chain_identity.py`]; årsaken (symmetrimidling, ekte variasjon, modellering) er ikke undersøkt. 7USN: B- og χ-intervaller fra 13 av 16 kjeder, Fe–O-avstander fra de tre første.
- **7A6A:** brukt bare til vannsjekken (Na⁺ i sted A, 0,60 Å fra 7URH-Fe-posisjonen; nærmeste vann til ND2-posisjonen 3,29 Å; alle 24 kjeder like). At ionet er Na⁺ er en modellbeslutning ved 1,15 Å kryo-EM [Ikke verifisert]; vann i kryo-EM-modeller er mindre robuste enn i røntgen.
- **Kraftfelt og metall:** 12-6-4 (Li & Merz) og MCPB.py kun fra søkesammendrag; om Fe²⁺/Fe³⁺ har parametre og støttes i pmemd/OpenMM/GROMACS er ikke sjekket. Ingen MD er kjørt; alle ns/dag, GPU-døgn, atomtall for L1–L4 og FEP-feil (≈ 2 kcal/mol) er hukommelse eller grove anslag.
- **Fra hukommelsen:** Fe–O/N-lengder (2,0–2,3 Å), M–O=C-vinkler, spinntilstander, DFT-terskler (15 og 10 kcal/mol), Fe³⁺-hydrolyse ved pH 6,2, ≈ 650 nm for diferrisk peroksid, isotopeffekt-forventninger, xtb-nøyaktighet for Fe.
- **Ikke gjort:** konserveringsanalyse (A3 er bare forslag); CAVER/HOLE-kjøring; PROPKA/APBS; D4 utover 3AJO og 7A6A; QM. 3AJO har Mg, ikke Fe. Krystallkontakter i 7URH (Lys104–nabo) kan påvirke rotameren.
- **Sannsynlighetene** i del 5 og 7 er subjektive, ikke kalibrerte og laget før nye data; de er ikke resultater.
