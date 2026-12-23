# Delanalyse B (kanaler, dynamikk, protonering): beregningsforslag B1–B15

> **Om denne filen.** Underlag til `forskningsretninger.md` (kapittel 6, spor B). Skrevet av en underagent 17. desember 2026. Teksten er lett redigert: interne arbeidsnavn og lokale filstier er fjernet, og henvisninger til de andre delanalysene er gjort leselige. Innholdet er ellers delanalysens eget og er **ikke gjentatt** utenom det som er oppført som kontrollert i Tabell B1 i hovednotatet.
>
> **Begrepskart mot hovednotatet.**
>
> - Delanalysens porter **G0–G3** er porter i Tabell 9 i hovednotatet: G0 og G2 er port 3 «Metall», G1 er port 4 «Stabilitet» og G3 er port 6 «Barriererealisme». De har ingenting med forslagene G1–G3 (spor G) å gjøre.
> - **Variantblokkene** A0, A1, E, X, F, C, S og PROX (avsnitt 7) skrives «blokk A0» osv. i hovednotatet, for å skille dem fra forslags-ID-ene (blokk A1 er noe annet enn forslag A1).
> - **B13** (ringsidekjedene Asn127, Gln130 og Glu131) er slått sammen med A1 i hovednotatet.
> - **Prediksjonene P1–P6** føres inn i prediksjonsloggen (F3).
> - «**Hovedanalysen**» viser til strukturoppslaget i kapittel 2 i hovednotatet og til `strukturoppslag/`.
> - **Poengene** her er delanalysens egne. De endelige står i `poengtabell/forslag.tsv` og i kapittel 4 i hovednotatet.
>
> **Rettelser og forbehold fra hovednotatet.**
>
> - Påstanden om «24 uavhengige kjeder» eller åtte uavhengige trefoldskanaler i 8CU8 (blant annet i punkt 9 i avsnitt 1) gjelder modelleringsvariasjon og ikke uavhengige målinger: kjedene er identiske kopier unntatt Glu131, som er modellert i tre konformasjoner, og Asp127 i kjede P (`strukturoppslag/resultater/kjedekopier_8CU8.txt`).
> - PROPKA-medianene for Glu131 (FTN-1 6,15, FTN-2 4,79) er kontrollert mot utdatafilene, se `underlag/data/propka_ringrester.tsv`. PROPKA gir svært høye pKₐ-verdier for noen karboksylater i innsnevringen (Glu130 11,3 i FTN-2, Glu134 11,6 i HuHF), altså nøytrale ved pH 6,2, og er upålitelig med ±1–2 enheter. Ringmålene (`underlag/data/ringmaal_*.json`) er ikke gjentatt.
> - Antallet HuHF-lignende PDB-oppføringer (160) bygger på et grovt, ikke-validert 6-mer-filter. Listene står i `underlag/data/huhf_lignende_oppforinger.tsv` og `underlag/data/andre_ferritiner_oppforinger.tsv`.
> - Litteraturopplysninger i delanalysen er på sammendragsnivå eller fra hukommelsen. Se kapittel 7 i hovednotatet.

---

*Utkast fra delanalyse B, 17. desember 2026. Gjelder rapporten «Kanaler i ferritin» (avsnitt I.1–I.9, II.1–II.9, III.2–III.3). Rapport-repoet er ikke endret. Skript: `underlag/skript/spor-b/` (rings.py, seqres_count.py, make_asm_pdb.py, propka_map.py). Data: `underlag/data/`.*

## 0 Merking, poengsetting og forutsetninger

**Evidensmerker.** [Rapport] = står i rapporten (avsnitt oppgitt). [Strukturoppslag] = jeg har regnet det ut fra deponerte koordinater (oppføring, kjede/rest, verdi oppgitt). [Avledet] = enkel utregning fra oppgitte tall. [Forslag]/[Hypotese] = idé. [Ikke verifisert] = litteratur eller kunnskap fra hukommelsen som jeg ikke har sjekket. [Delvis verifisert: søkesammendrag] = sett i et WebSearch-sammendrag av en kilde; siden er ikke åpnet av meg og tallene bør derfor behandles som ikke verifisert. [Verifisert: kilde] brukes ikke her, fordi jeg ikke fikk åpnet noen primærkilde (se avsnitt 8).

**Poengskala** (1–7, høyere = bedre/enklere): D data og materiale, M metode og kompetanse, R ressurser og tid, T tolkbarhet og risiko. G = gjennomsnitt av D, M, R, T (uavrundet verdi oppgis først, deretter avrundet; x,5 rundes opp). V = verdi for å skille mellom hypotesene for 10×-forskjellen eller Asn106. Grunnantakelser: arbeidsstasjon med 1–4 moderne GPU-er (eller tilsvarende skybudsjett) i noen uker; våtlab = samarbeid med lab som har uttrykk, rensing, anaerob håndtering og stoppstrøm; prosjektets pipeline finnes, men ikke i repoet. Hvert forslag oppgir hvordan G endres hvis antakelsene svikter eller forbedres. G måler bare gjennomførbarhet: et forslag kan ha høy G og lav V (B10) eller omvendt (B11).

## 1 Kritisk helhetsvurdering (hva er riktig spørsmål?)

1. **10× er bare 1,3 kcal/mol.** ΔΔG‡ = RT ln 10 = 5,6 kJ/mol = 1,34 kcal/mol ved 293 K (20 °C) [Avledet]. Det er mindre enn den systematiske feilen jeg venter fra ikke-polariserbare Fe²⁺-kraftfelt for karboksylatbinding (flere kcal/mol [Ikke verifisert]). Konsekvens: beregninger må utformes som **differanser mellom nære varianter med felles kraftfelt**, med robusthetsplan på tvers av kraftfelt. Absolutte barrierer brukes bare som konsistenssjekk.
2. **Kalibreringsvindu fra HuHF.** Rapporten oppgir k = (7,9 ± 0,4)×10⁵ M⁻¹ s⁻¹ for HuHF (pH 6,5, 25 °C) [Rapport I.9, tabell 13]. Smoluchowski-fangst for en sfærisk mottaker med R ≈ 5 Å og D(Fe²⁺) ≈ 0,72×10⁻⁵ cm² s⁻¹ [Ikke verifisert] gir k_D ≈ 2,7×10⁹ M⁻¹ s⁻¹ per kanalåpning, ≈ 2,2×10¹⁰ M⁻¹ s⁻¹ for åtte åpninger [Avledet, grovt]. Forholdet k/k_D ≈ 4×10⁻⁵ tilsvarer en effektiv barriere på ≈ 6 kcal/mol (usikkerhet ±3). Hvis kanalen er hastighetsbestemmende, bør en beregnet PMF-barriere (fra bulk) for HuHF ligge på høyst ca. 6–9 kcal/mol; verdier over ca. 10–12 tyder på kraftfelt-, protonerings- eller to-ion-feil, ikke på biologi. Dette er en falsifiserbar konsistenssjekk uten å vite noe om FTN.
3. **Sub-ångstrøm-radiene betyr ikke «for trangt for Fe²⁺».** Kontaktavstanden mellom et ion på aksen og O i ringplanet er r_fri + r_vdW(O) ≈ r_fri + 1,5 Å. I 7USN ligger Asn127 OD1 2,0 Å fra aksen og Glu131-O 2,1–2,3 Å; i 7URH ligger Asp127-O 2,6 Å, Glu130-O 2,5 Å og Glu131-O 2,3–2,8 Å fra aksen [Strukturoppslag, avsnitt 2]. Fe–O i høyspinn Fe(II)–O-komplekser er ca. 2,0–2,2 Å [Ikke verifisert]. Et delvis dehydrert Fe²⁺ passer altså i ringplanene med tre O-ligander. Kanalen er et **metallbindende tunnelsystem**, ikke et sterisk blokkert rør. Spørsmålet er energien ved å bytte vann mot ringligander og stegene mellom ringene (3,4–4,9 Å), ikke radiusen. Det er også en naturlig forklaring på at gjennomsnittspotensialet ikke følger hastigheten [Rapport III.2 punkt 5].
4. **Tre ringer i serie og to-ion-modellen.** Alle tre kanaltyper har tre ringer med 3,4–5,0 Å mellomrom (Glu/Thr131, Asp/Asn127, Glu/Gln130; tabell 2.1). Chandramouli et al. (2019) rapporterer i froskeferritin at ledning av Fe²⁺ krever to ioner, at Fe²⁺ forskyves fra et indre sted stabilisert av D127, og at E130 kan være en selektivitetsport [Delvis verifisert: søkesammendrag, https://iris.cnr.it/handle/20.500.14243/344764]. FTN-nummereringen sammenfaller med froskens, så **FTN-1 (Asn127/Gln130) er en «naturlig D127N/E130Q»-variant av froskeferritin**, mens FTN-2 og HuHF har de karboksylatene modellen krever. To-ion-mekanismen (B11) er derfor den mekanistisk skarpeste hypotesen for FTN-1 mot FTN-2 og forklarer også hvorfor HuHF D131N mister den raske fasen [Rapport I.9].
5. **Kraftfelt og ligandutveksling.** Fe²⁺-kraftfelt overbinder trolig karboksylat (ingen polarisering eller ladningsoverføring), og spinntilstand håndteres ikke [Ikke verifisert]. Vannutveksling rundt Fe²⁺ har k_ex av størrelsesorden 10⁶–10⁷ s⁻¹ (τ ≈ 0,1–1 µs) [Ikke verifisert, fra hukommelsen]. Ligandutveksling er altså selv en langsom frihetsgrad: PMF langs z alene gir hysterese. **CV-settet må inkludere koordinasjon** (antall protein-O og vann-O i første skall).
6. **HuHF som tiebreaker for varianter.** Av 30 differerende posisjoner med pålitelig HuHF-tilordning er HuHF = FTN-2 i 10 og = FTN-1 i 2 [Avledet fra tabellen i vedlegg A i hovednotatet, `strukturoppslag/resultater/forskjeller_36.md`]. De to er FTN 158 og 162 (Leu165/Leu169 i HuHF). HuHF er rask og har *Leu* som FTN-1 i firefoldsporen, så Leu/Val alene kan ikke forklare hastigheten. Posisjonene der HuHF = FTN-2 inkluderer D127, F128, E130 (trefold), E64 (G60E) og K108 (R104K) nær FC, og fem distale. Evidensen er svak (n = 30), men nyttig for å rangere varianter.
7. **Rapportens motiv (118/127/130) er ikke hele kanalen.** Hovedanalysens kart viser flere differanser innen 12 Å fra aksen: trefold G115S, I116T, E118G, Q119N, R120H, N127D, Y128F, Q130E, E135D, H139K; firefold A154V, L158V, L162V, E167H. Blokkvarianter (avsnitt 7) er derfor bedre enn rapportens variantliste.
8. **Firefold har ingen kinetikk.** Alle firefoldsresultater er hypotesegenererende. Billig MD først (B4a); reaktiv protonoverføring (B4b) bare hvis vannledninger er hyppige.
9. **«Symmetrirelaterte kanaler» er ikke alltid identiske.** I 8CU8 (24 uavhengige kjeder i P1) varierer nærmeste O-avstand til aksen for Glu131-ringen mellom 1,4 og 4,6 Å på tvers av de åtte kanalene, og fri sfæreradius på aksen varierer fra −0,12 til 1,37 Å [Strukturoppslag, 8CU8]. I 7A6A og 3AJO er kanalene identiske (symmetri pålagt). Variasjon innen én modell er dermed like stor som forskjellen mellom proteinene (0,61 mot 0,90 Å); fordelinger, ikke gjennomsnitt, bør rapporteres (B3, B9).

## 2 Lette strukturoppslag utført her (avgrensede kontroller, ikke replikasjon av rapporten)

Metode: assembly 1 bygd med gemmi (24 kjeder i alle fem oppføringer), akser fra Cα til nøkkelrest (127/162 i FTN; 131/169 i HuHF), z = avstand fra burets sentrum langs aksen (positiv utover), ρ = radial avstand til aksen. Fri radius er største kule sentrert på aksen med Bondi-lignende radier (O 1,52, N 1,55, C 1,70, S 1,80 Å); det er **ikke** prosjektets plan-metode, og avviker fra rapportens verdier med ca. 0,0–0,15 Å for 3AJO, 7A6A, 7USN og 7URH. Tall: median (min–maks) over de åtte trefoldskanalene og seks firefoldskanalene. Kontroll av hovedanalysens avstander: min. tungatomavstand til egen akse i 8CU8 stemmer med hovedanalysens verdier for alle sammenlignede posisjoner (G118 6,7; N119 7,8; D127 2,9; F128 7,1; E130 2,9; D135 9,5; K139 11,3; V154 7,5; V158 3,7; V162 3,6; H167 9,4 Å) [Strukturoppslag, 8CU8]. 7URH gir 0,0–0,5 Å avvik.

**Tabell 2.1 Trefoldsringer** (FTN-nummer; z i Å; ρmin = nærmeste sidekjede-hodeatom til aksen; nabo = minste hode-hode-avstand mellom nabokjeder i ringen). HuHF-oppføringene er gitt med FTN-ekvivalent (HuHF-nummer = FTN + 4).

| Oppføring | Ring 131 (Glu/Thr) | Ring 127 (Asp/Asn) | Ring 130 (Glu/Gln) | Inngang 118 | På-akse fri radius (min over kanaler) |
|---|---|---|---|---|---|
| 7URH FTN-2 | z 43,2; ρmin 2,3–2,8; nabo 5,0 | z 48,1; ρmin 2,6; nabo 4,6 | z 52,5; ρmin 2,5; nabo 4,4 | Gly118: z 59,7; ρmin 6,9 | 0,76/0,88/1,00 Å (z 44,0–51,8) |
| 7USN FTN-1 | z 45,1; ρmin 2,1–2,3; nabo 3,9 | **Asn127: z 48,5; ρmin 2,0; nabo 3,5** | z 52,8; ρmin 2,7; nabo 4,8 | Glu118: z 60,8; ρmin 3,3–3,6; nabo 6,0 | 0,47/0,50/0,52 Å ved Asn127 OD1 (z 49,0); Glu131 0,75 Å (z 45,5) |
| 8CU8 FTN-2 | z 44,5; **ρmin 1,4/3,0/4,6**; nabo 6,2–8,0 | z 49,3; ρmin 2,9; nabo 5,1 | z 53,8; ρmin 2,9; nabo 5,0 | Gly118: z 60,8 | −0,12/0,62/1,37 Å |
| 3AJO HuHF | Thr135: z 44,5; ρmin 3,9 | Asp131: z 47,4; ρmin 3,3; nabo 5,7 | Glu134: z 51,9; ρmin 2,6; nabo 4,5 | Thr122: z 59,8; ρmin 4,3 | 1,10 Å (Glu134 OE1, z 51,2) |
| 7A6A HuHF | Thr135: z 45,1; ρmin 3,7 | Asp131: z 48,1; ρmin 2,9; nabo 5,0 | Glu134: z 52,0; ρmin 2,2; nabo 3,9 | Thr122: z 59,5; ρmin 3,9 | 0,71 Å (Glu134 OE2, z 51,0) |

**Tabell 2.2 Firefoldsringer.**

| Oppføring | Ring 166 (Glu/His) | Ring 162 | Ring 158 | Rest 167 | På-akse fri radius |
|---|---|---|---|---|---|
| 7URH FTN-2 | z 40,0; ρmin 2,8–2,9; nabo 4,0–4,1 | Val: z 46,2 | Val: z 51,3 | His167: ρmin 11,9; 8,5 Å fra Glu166-ringens hodeatomer | 1,24 Å (Glu166, z 40,5) |
| 7USN FTN-1 | z 40,3; ρmin 2,8–3,1; nabo 3,8–4,0 | Leu: z 46,2; ρmin 2,4 | Leu: z 50,1; ρmin 2,7 | **Glu167: z 42,1; ρmin 11,1; 6,9–7,9 Å (median 7,3) fra Glu166-ringen** | 0,74–0,75 Å (Leu162 CD1, z 47,0–47,2) |
| 8CU8 FTN-2 | z 40,9; ρmin 3,2; nabo 4,0 | Val: z 47,3 | Val: z 52,6 | His167: 8,6 Å fra ringen | 1,68–1,69 Å (Glu166, z 41,2) |
| 3AJO HuHF | His173: z 42,4 | Leu: z 47,5 | Leu: z 51,6 | Thr174: 6,1 Å | 1,01 Å (His173 CE1, z 42,0) |
| 7A6A HuHF | His173: z 42,7 | Leu: z 47,7 | Leu: z 51,7 | Thr174: 6,2 Å | 0,88 Å (His173 CE1, z 42,2) |

Glu166-karboksylatene i naboenheter står 3,8–4,1 Å fra hverandre (O···O-avstand mellom hodegrupper) [Strukturoppslag, 7URH/7USN/8CU8]. Det er for langt for en direkte hydrogenbinding, men nært nok til sterk elektrostatisk kobling: titreringen av de fire restene kan ikke behandles uavhengig. [Hypotese] Koblet titrering gir netto −2 til −3 e ved pH 6,2, ikke −4 e som rapportens øvre grense.

**Ioner i deponerte kanaler** (ikke-vann heteroatomer innen 8 Å fra en akse, z 25–65) [Strukturoppslag]:
- 3AJO (HuHF i 2 M MgCl₂): Mg²⁺ på trefoldsaksen ved z 48,5 (occ 0,74; B 57,3) og z 54,6 (occ 0,32; B 10,5), 6,1 Å fra hverandre; Mg²⁺ utenfor aksen ved z 43,4, ρ 4,9 (occ 1,0; B 15,2); **Mg²⁺ også på firefoldsaksen** ved z 39,4 (occ 0,28) og z 44,8 (occ 0,34) på hver side av His173-ringen.
- 7A6A: Na⁺ på trefoldsaksen ved z 50,1 (occ 1,0; B 42,8) mellom Asp131- (z 48,1) og Glu134-ringen (z 52,0).
- 7URH, 7USN, 8CU8: ingen ikke-vann heteroatomer innen 8 Å fra noen akse. Disse sidene er derfor mulige valideringsmål for kraftfeltet (Mg²⁺ i HuHF, Na⁺ i 7A6A) i B1/B3.

**Titrerbare grupper i en sylinder rundt aksen** (sidekjede-hodesentroider med ρ < 14 Å, z 33–60; median per kanal) [Strukturoppslag]: trefold 7URH: Asp 9, Glu 9, His 6 (+ Lys 6, Arg 3); 7USN: Asp 3, Glu 9, His 9 (+ Lys 3, Arg 4, Tyr 3). Firefold 7URH: Asp 4, Glu 8, His 4 (+ Lys 4, Tyr 4); 7USN: Asp 4, Glu 12 (+ Lys 4, Tyr 4). Et CpHMD-sett per kanal er dermed ca. 20–25 (trefold) og 16 (firefold) Asp/Glu/His.

**PROPKA 3.5.1 kjørt av meg på protein-only 24-merer** (assembly 1, vann og metaller fjernet; tre kjerner, ca. 3 min) [Strukturoppslag]; ikke nøyaktig rapportens PDB2PQR-oppsett, så avvik på 0,3–0,6 pK-enheter fra rapportens verdier er mulig. Medianverdi [min–maks over kjedekopier]:
- **7USN (FTN-1):** Glu131 6,2 [5,5–6,9]; Glu118 5,5 [5,4–5,7]; His139 6,0 [5,7–6,5]; His114 4,2; Glu166 6,6 [5,8–7,5]; Glu167 4,5 [4,2–4,8]. Bare sju resttyper i hele skallet har kopier med pKa 6,0–7,2: **Glu131 (16 av 24 kopier; 3,1 Å fra aksen, z 45,2)**, Glu166 (12), His139 (12; 13 Å fra aksen), og avsides Glu136, Glu57, Glu143, Glu103 (14–21 Å).
- **7URH (FTN-2):** Asp127 8,5 [7,6–9,3]; Glu130 11,3 [5,3–12,6]; Glu131 4,8 [4,0–5,6]; His114 4,2 [4,2–7,0]; Glu166 6,2 [4,6–7,0]; His167 2,7.
- **3AJO (HuHF):** Asp131 7,1 [6,7–8,3]; Glu134 11,6 [8,0–12,9]; His118 7,7 [7,4–7,8]; His173 2,9 [2,0–3,9]; ingen Glu131-lignende gruppe (Thr135).

**Tolkning [Hypotese, støttet av egen PROPKA-kjøring].** Rapportens uidentifiserte pH-følsomhet i FTN-1 (230 mV mellom pH 6,2 og 7,0; I.3) kommer trolig fra **Glu131-ringen** (HuHF Thr135-posisjonen), som er nøytral eller ionisert avhengig av kjedekopi og pH, og sekundært fra His139. I FTN-2 og HuHF har Glu131/Thr135 ingen slik pKa i vinduet, og Asp127/Glu130 er nøytrale ved begge pH-verdier (pKa 7,1–11,6) [stemmer med rapportens tabell 7]. Hvis protoneringstilstanden settes ved hard terskel (nøytral hvis pKa > pH; slik jeg kjenner PDB2PQR, [Ikke verifisert]), blir et hopp av kjedekopier med pKa mellom 6,2 og 7,0 et stort trinn i potensialet, mens en reell titrering ville gitt en jevnere og trolig mindre endring. Sjekk i prosjektet: les `.propka`-filene som allerede finnes i arbeidsmappen (minutter). Spredningen mellom kjedekopier av samme ring (opptil ca. 2 pK-enheter) viser dessuten at enkeltstruktur-pKa er usikre; ensemble (B3) er bedre.

**Ferritinbestand i PDB-speilet** (`pdb_seqres.txt.gz`, snapshot 20260101, 61,7 MB; egen grov k-mer-filter, ikke validert) [Strukturoppslag]: 1 013 224 proteinkjeder skannet; 719 kandidatoppføringer. **160 «HuHF-lignende»** (> 50 % av HuHF-6-merene delt, grovt ≥ 90 % identitet): kjedeantall i asymmetrisk enhet 1: 61, 24: 64, 12: 18, øvrige 17. I tillegg 149 «FERRITIN LIGHT CHAIN», 40 «FERRITIN, MIDDLE SUBUNIT», 19 mitokondrielle, 84 bakterioferritin. Lister i `underlag/data/huhf_lignende_oppforinger.tsv` og `underlag/data/andre_ferritiner_oppforinger.tsv`.

**Tilgjengelighet.** 9I1C, 9I1D og 9I1E gir HTTP 404 i `20260101`-speilet (mmCIF-stien `i1/9i1c.cif.gz` osv.). Mitt gjett på valideringsrapport-stien i `20260415` ga 404 også for 7USN, så stien er trolig feil og eksistens er ikke bekreftet [Strukturoppslag/HEAD]. Strukturfaktorer for 7USN finnes i speilet (`r7usnsf.ent.gz`, 2,7 MB, HTTP 200). `www.ebi.ac.uk` (Europe PMC) er ikke på nettverkets tillatelsesliste (ENOTFOUND); jeg prøvde ikke flere verter.

## 3 Forslag

Felles tekniske valg for MD-forslagene (B1, B3, B4, B5, B7, B11, B12): helt skall (24-mer) i dodekaederboks med 1 nm polstring ≈ 0,25–0,4 M atomer [Avledet: 24 × ca. 2 600 tunge+H-atomer ≈ 62 k, pluss ca. 93 k vannmolekyler i kubisk boks]; alternativt subsystem (trimer eller tetramer + nabokjeder, 40–80 k atomer) med Cα-restraints i randen. Hastighet antas 100–300 ns/dag for helt skall og 300–1000 ns/dag for subsystem på én moderne GPU [Ikke verifisert, grovt overslag]. Kraftfelt: ff19SB (eller ff14SB) med OPC/OPC3/TIP3P-FB, eller CHARMM36m; Fe²⁺ med Li–Merz 12-6-4 (parametre for 16 toverdige ioner i OPC3, OPC, TIP3P-FB og TIP4P-FB er publisert [Delvis verifisert: søkesammendrag, https://pmc.ncbi.nlm.nih.gov/articles/PMC8173364]; at Fe²⁺ er blant dem og verdiene må leses fra tabellene [Ikke verifisert]). Støtte for 12-6-4 og CV-restraints på GPU avgjør programvarevalg [Ikke verifisert].

---

**B1 – Fe²⁺-PMF gjennom trefoldskanalen, ett ion (FTN-1, FTN-2, HuHF)**

*Spørsmål/hypotese.* [Hypotese] Hastighetsforskjellen skyldes (delvis) frienergiprofilen for Fe²⁺ langs trefoldsaksen. (H-inn) Glu118-ringen i FTN-1 (z 60,8 Å; ρmin 3,3–3,6 Å) gir en innfangingsbrønn som er dårlig koblet til trangen, mens Gly118 i FTN-2 gir en åpen trakt. (H-trang) Asn127/Gln130 gir et høyere eller dypere hinder enn Asp127/Glu130 i z ≈ 43–53 Å. Nullhypotese: ΔΔG‡(FTN-1 − FTN-2) < ca. 1 kcal/mol innen feilen.

*Hva gjøres.* Systemer: 7USN (FTN-1), 7URH og 8CU8 (FTN-2), 3AJO og 7A6A (HuHF). Protonering fra B2a i to scenarier («alle ionisert» og «PROPKA/PB-MC-konsensus»). 0,15 M NaCl. Paraplyprøvetaking langs z (aksekoordinat fra burets sentrum; 0,5 Å-vinduer i z 40–62 Å, 1 Å utenfor; flatbunnet radialrestraint ρ < 6 Å) kombinert med koordinasjonstall for protein-O som andre CV (2D-US eller well-tempered metadynamikk), fordi ligandutveksling er langsom. 3 uavhengige replikater, 20–50 ns per vindu, MBAR, feil fra replikater og blokkmidling. Kontroller: (i) Mg²⁺ og Na⁺ i HuHF skal gi minima nær deponerte steder (3AJO z 48,5 og 54,6; 7A6A z 50,1); (ii) Fe²⁺ i ren vannboks: CN = 6, Fe–O ≈ 2,1 Å; (iii) nøytral mot ionisert ring som sensitivitet; (iv) tre Fe²⁺-modeller (12-6-4, ladningsskalert/ECC-lignende, og NBFIX tilpasset B6a). Analyse: PMF → D(z) → rate med Kramers/Smoluchowski, sammenlignet med Δlog k = 1 og kalibreringsvinduet (≈ 6 kcal/mol, punkt 1.2).

*Hva avgjør/falsifiserer.* (a) Barriere(FTN-1) − barriere(FTN-2) ≥ 1,3 kcal/mol, lokalisert i innfangings- eller trangområdet, robust over kraftfelt: støtter kanalhypotesen og sier hvilken ring. (b) Differanse < 1 kcal/mol over alle kraftfelt: kanalen i denne modellen skiller ikke FTN-1 fra FTN-2; vekten flyttes til FC-/utgangsregionen (annen agent) og trinn etter innpassasje. (c) Absolutt barriere for HuHF ≫ 10 kcal/mol eller rangeringen snur mellom kraftfelt: ingen konklusjon, gå til B6a/B2a og B11. Kritisk: bare én ion tillates her; B11 tester to-ion-mekanismen.

*Forutsetninger/avhengigheter.* B3 (stabilt system), B2a (protonering), B6a (kraftfelt-benchmark), valg av Fe²⁺-parametre.

*Ressursoverslag [Ikke verifisert, grovt].* 1D-serie: ca. 45 vinduer × 30 ns × 3 replikater × 3 proteiner ≈ 12 µs, dvs. 20–80 GPU-dager avhengig av subsystem/helt skall. Kraftfeltsensitivitet ×2–3.

*Risiko/fallgruver.* Overbinding av Fe²⁺ til karboksylat; hysterese fra ligandutveksling; sidekjederotamerer (Glu131, Asn127) som er langsomme; kretsløp mellom protonering og binding (bundet Fe²⁺ endrer ringens pKa; B2); mangel på ion-ion-skjerming i ett-ion-bildet; lukket bur: ioner inne i hulrommet endrer potensialet. En feilaktig «ring-nøytral» antakelse kan flytte PMF med tiere kcal/mol.

*Poeng.* D=6, M=4, R=4, T=3 → G=4,25 → **4**; **V=6** (direkte test av kanalhypotesen, men en nullkonklusjon er ikke avgjørende). G-sensitivitet: uten GPU R=1 (G 3,5, i praksis ikke gjennomførbart); med 4 GPU-er eller sky R=5 (G 4,5); med bestått kraftfelt-benchmark (B6a) T=4 (G 4,75).

---

**B2 – Koblet protonering og pH-kobling til Fe²⁺-binding**

*Spørsmål/hypotese.* Hvilke grupper bestemmer ladningen i ringene ved pH 6,2–7,0, hvordan kobles de til hverandre og til bundet Fe²⁺, og hvilke grupper gir FTN-1s pH-følsomhet? [Hypotese] Fe²⁺-binding til Asp127/Glu130-ringene (nøytrale i apo-tilstand ifølge PROPKA, pKa 7,1–11,6) er koblet til protonfrigjøring; dette gir en testbar prediksjon av log k mot pH og en forklaring på at gjennomsnittspotensialet ikke følger hastigheten.

**B2a – PB/MC-titrering med kobling og PB-dekomposisjon (CPU).** *Hva gjøres.* (1) PROPKA-identifikasjon er allerede gjort her (avsnitt 2): Glu131 er hovedkandidat for FTN-1s pH-sprang. (2) Gjenta rapportens åtte betingelser med **brøkladninger** (Henderson–Hasselbalch eller PB/MC-gjennomsnitt) i stedet for hard terskel. (3) PB/MC med kobling for alle titrerbare grupper i 24-meren (kandidater: PypKa, MCCE2, Karlsberg+, H++ [Ikke verifisert; ingen er testet her]), med ε_p = 4 og 8–10 som følsomhetsanalyse, og med Fe²⁺ som punktladning på aksen ved ringsteder (FTN-2: z 43,2/48,1/52,5; FTN-1: z 45,1/48,5/52,8) for pH-avhengig bindingsenergi og H⁺-koblingstall. (4) **Hovedanalysens billige PB-kontroller** i prosjektets eksisterende oppsett: (a) ladning-av for Glu167 i FTN-1 (og His167 i FTN-2 satt 0 mot +1) ved firefoldsposisjon 166. Grovt overslag [Avledet]: fire ladninger 11–12 Å fra aksen gir ca. 10–250 mV avhengig av ε_eff (4–78) og Debye-skjerming (κ⁻¹ ≈ 7,9 Å ved 0,15 M), altså samme størrelsesorden som rapportens ekstra −89 mV (−142 mot −53 mV); hypotesen kan ikke utelukkes og avgjøres raskt med PB. (b) «Ladning-av-skann»: PB er lineær i ladningene, så en enhetsladningsløsning per titrerbar rest i 14 Å-sylinderen (ca. 21–24 grupper per trefoldskanal) gir hver rests bidrag til φ(akse) ved superposisjon; identifiser gruppene bak 230 mV. (c) Begge amidorienteringer for Asn127/Gln130 i PB (rapportens I.3-spørsmål). *Hva avgjør.* Lokaliserer pH-følsomheten (Glu131-ring) og Glu167-bidraget; gir de to protoneringsscenariene til B1/B3. *Risiko.* Dielektrisk modell for vann i trange porer er usikker (±1–2 pK-enheter for begravde karboksylatklynger [Ikke verifisert]); bruk som følsomhetsanalyse, ikke punktestimat. *Poeng.* D=6, M=5, R=6, T=4 → G=5,25 → **5**; **V=4** (forutsetning for B1/B3; kan svekke «protoneringsmodell»-forklaringen). G-sensitivitet: uten prosjektets pipeline D=5 og M=4 (G 4,75→5).

**B2b – Konstant-pH-MD i eksplisitt vann.** *Hva gjøres.* Kontinuerlig CpHMD med PME i Amber22 `pmemd.cuda` (Harris et al. 2022: parametre for Asp, Glu, His, Cys, Lys i ff14SB/ff19SB og CHARMM c22; RMSD 0,76 pH-enheter mot forsøk for seks proteiner; finite-size-korreksjon eller større boks anbefales) [Delvis verifisert: søkesammendrag, bioRxiv 10.1101/2022.06.04.494833, https://ouci.dntb.gov.ua/works/4NrzZwY4]. Alternativt GROMACS-gren med λ-dynamikk (Aho et al. 2022; FMM-versjon 2024) [Delvis verifisert: søkesammendrag, https://arxiv.org/abs/2410.01626; uavklart om i hovedlinjen]. pH-REMD, 5–6 pH-verdier (5,0–7,5), titrerbart sett = ringene (trefold: 118, 127, 130, 131, His114; firefold: 166, 167) pluss 14 Å-sylinder. Fe²⁺ kan ikke titreres i CpHMD: kjør egen serie med Fe²⁺ plassert ved ringsted (punkt 3 i B2a gir startpunkt). *Hva avgjør.* Om ringene i FTN-2/HuHF er nøytrale (PROPKA) eller delvis ioniserte, og om Glu166-ringen har −2…−3 e. *Risiko.* Nettoladning og finite-size i periodiske bokser; sampling av koblede ringer; Fe²⁺ utenfor metodens parametrisering; dyrt (flere pH-replikater). *Poeng.* D=4, M=3, R=3, T=3 → G=3,25 → **3**; **V=4**. G-sensitivitet: bare Glu166-ringen i subsystem gir R=4, G 3,5 → 4.

---

**B3 – Likevekts-MD: radiusfordelinger, hydratisering og ensemble-elektrostatikk**

*Spørsmål.* Er den statiske forskjellen (flaskehals 0,61 mot 0,90 Å; bredere FTN-2-inngang) robust under termisk bevegelse, og konvergerer ulike startmodeller (3AJO mot 7A6A; 7URH mot 8CU8) til samme fordeling? Rapporten ber om dette i I.2 og I.7.

*Hva gjøres.* 7USN, 7URH, 8CU8, 3AJO, 7A6A i full skall og subsystem, 3 replikater × 300–500 ns etter 50–100 ns ekvilibrering, uten Fe²⁺, 0,15 M NaCl, to protoneringsscenarier (B2a). Analyse: fri radius per ring og flaskehals langs z (CAVER 3.0 støtter MD-trajektorier, [Rapport ref. Chovancova 2012]; HOLE/MDAnalysis og CHAP som alternativer [Ikke verifisert]), rotamerfordelinger (χ1/χ2 for Glu131, Asp/Asn127, Glu/Gln130, Glu/Gly118), ρmin-fordelinger, vannantall og vannorientering i ringregionen, Na⁺/Cl⁻-belegg, og APBS på 100 øyeblikksbilder per system (ensemble-φ langs aksen). Test: spesielt om 8CU8s spredning (Glu131 ρmin 1,4–4,6 Å) er reell dynamikk eller modelleringsartefakt (B13).

*Hva avgjør/falsifiserer.* Overlapper 5–95 %-intervallene for flaskehalsradius i FTN-1 og FTN-2 mer enn ca. 50 %? Da er den statiske forskjellen støy, og vekten flyttes til ligandkjemi (B1/B6). Åpner ringene seg for et dehydrert Fe²⁺ (r_fri ≥ 0,6 Å hyppig)? Konvergerer startmodellene? Nøytral/ionisert ring: endres bildet?

*Forutsetninger.* B2a for protonering. *Ressurs.* 5 systemer × 3 × 300 ns = 4,5 µs; ca. 30 GPU-dager for helt skall, ca. 8 dager for subsystem [Ikke verifisert, grovt]. *Risiko.* Kraftfeltavhengig sidekjededynamikk; krystallpakking i startmodellene kan gi hukommelse (7USN i P 2 3 med 16 kjeder; 3AJO i F 4 3 2 ved pH 9 i 2 M MgCl₂); kritisk blikk: ensemble-PB løser ikke protoneringsmodellen eller at kontinuum med faste ladninger ligger utenfor gyldighetsområdet [Rapport I.3], så B3 er en diagnose av sidekjedemobilitet, ikke av energetikk.

*Poeng.* D=6, M=6, R=4, T=5 → G=5,25 → **5**; **V=4** (nødvendig forutsetning, testar robusthet av det statiske funnet). G-sensitivitet: subsystem eller 2 GPU-er R=5 (G 5,5 → 6); uten GPU R=1 (G 4,5 → 5, men ikke gjennomførbart).

---

**B4 – Firefoldskanalen**

**B4a – Vannbesetning, dewetting og Glu166-ring (MD).** *Spørsmål.* Er firefoldsporen våt, og er FTN-2s videre pore (Val158/Val162, fri radius 1,24–1,69 Å) mer våt enn FTN-1s (Leu, 0,74 Å)? Hva gjør Glu166-ringen (pKa 6,2–6,6, nabo-avstand 3,8–4,1 Å) ved ulike protoneringstilstander? Hvorfor har mitokondrieferritin (LLH, 0,48 Å) trangere pore enn HuHF (LLH, 0,86 Å)? Statiske radier (0,7–1,7 Å) er langt under vannradien (ca. 1,4 Å) for alle unntatt 8CU8, så vann i poren krever sidekjedebevegelse [Rapport II.2]. *Hva gjøres.* Firefoldskanal i subsystem (4 kjeder + naboer) og helt skall for 7USN, 7URH, 8CU8, 3AJO, og 7O6D (mitokondrieferritin; ikke lokalt, må hentes; finnes trolig i speilet), 3 × 500 ns, Glu166-ring ionisert og 2/4 protonert (flere tilstander fra B2). Observabler: vanndensitet n(z), andel tid med sammenhengende vannsøyle gjennom z 38–58, krysninger, vannledninger (graf over H-bindinger), Na⁺/Cl⁻/Mg²⁺-belegg (3AJO har Mg²⁺ ved z 39,4 og 44,8), radiusfordeling. *Avgjør.* (i) FTN-2 våt og FTN-1 tørr: støtter rapportens firefoldshypotese (II.9); (ii) begge tørre i > 95 % av tiden: svekker protonkjedeforslaget; (iii) begge våte med like hyppig vannledning: firefold forklarer ikke 10×. For mito mot HuHF: først B9 (ligger 0,48 Å utenfor HuHF-familiens fordeling?), deretter MD. *Risiko.* Dewetting-kinetikk er langsom (µs); radius i sidekjedeforandring; kraftfeltavhengig hydrofobisitet. *Poeng.* D=6, M=5, R=5, T=5 → G=5,25 → **5**; **V=3** (ingen firefoldskinetikk; hypotesegenererende, men kan svekke én hypotese).

**B4b – Protonoverføring (MS-RMD/EVB eller SCC-DFTB3/MM eller ML/MM).** *Realistisk?* Bare betinget. *Hva gjøres.* Kun hvis B4a viser vannledninger i ≥ 5–10 % av tiden: PMF for overskuddsproton langs aksen med Glu166-ring i to protoneringstilstander; MS-RMD/EVB-oppsett med karboksylater er ikke ferdig tilgjengelig [Ikke verifisert]. *Avbryt* hvis ledningssannsynlighet < 5 %. *Poeng.* D=3, M=2, R=2, T=3 → G=2,5 → **3**; **V=2**.

---

**B5 – Variantdesign i blokker, låst prediksjonsliste og retrospektiv kalibrering**

*Spørsmål.* Hvilke posisjonsblokker (ikke bare rapportens 118/127/130/158/162) kan forklare 10×, og kan beregningsprotokollen reprodusere kjente varianteffekter før den brukes på ukjente? Blokkene, designet og prediksjonslisten står i avsnitt 7.

*Hva gjøres.* (1) **Retrospektiv kalibrering**: beregn D131N i HuHF mot mitokondrieferritin (Bugg et al. 2026a: HuHF mister den raske fasen, mito påvirkes mindre [Rapport I.9]) og D131A/E134A (Levi 1996; registrert, ikke bekreftet [Rapport A.3]) med B1/B3-protokollen; bestått hvis fortegn og relativ størrelse stemmer (HuHF-effekt større enn mito-effekt med ≥ 1 kcal/mol). Reproduser kvalitativt Chandramouli-funnene (to-ion-krav, D127-sted, E130-port) i froskeferritin 3KA3 [Delvis verifisert: søkesammendrag; detaljer må leses fra fullteksten]. (2) **Prospektivt**: bygg varianter ved mutasjon og relaksering, kjør billig B3+B2a-skjerm for alle 16 kombinasjoner i et 2⁵⁻¹ fraksjonelt faktorielt design og B1 for ca. 6. (3) **Lås** `predictions_v1` (variantliste, metrikker, terskler, sannsynligheter) med dato og SHA-256 i repoet før produksjonskjøring. *Avgjør.* Hvilken blokk gir mesteparten av ΔΔG‡ (additivitet mot kooperativitet), om «kanal-chimera» (alle 14 posisjoner) er tilstrekkelig, og om protokollen er til å stole på. *Kryssreferanse.* FC-nære blokk C (V22I, G60E, R104K, A105F, A108E, N106V) og Asn106 behandles av den andre MD-agenten; stoppstrøm av variantene av den eksperimentelle agenten. *Risiko.* Kalibreringen har bare 1–2 datapunkter; konformasjonsrelaksering etter mutasjon er kort; mulig for sterk tillit til modellens rangering. *Poeng.* D=5 (9I1E-strukturen er ikke tilgjengelig; mutasjon i silico), M=5, R=4, T=4 → G=4,5 → **5**; **V=5** (eneste vei i denne delen til en falsifiserbar sammenligning av beregning og målt effekt).

---

**B6 – Fe²⁺-energetikk: kvantekjemi og maskinlærte potensialer**

**B6a – DFT-klynger og kraftfelt-benchmark.** *Spørsmål.* Hvor sterkt binder Fe²⁺ til karboksylat- mot amid-O (Asp/Glu mot Asn/Gln), hvordan påvirker protonering av karboksylatet bindingen, og hvilket kraftfelt reproduserer dette? *Hva gjøres.* Klynger: [Fe(H₂O)₆]²⁺, [Fe(H₂O)₅(HCOO)]⁺, [Fe(H₂O)₄(HCOO)₂], [Fe(H₂O)₃(HCOO)₃]⁻, og tilsvarende med formamid; ringmodeller (3 Asp127 + 3 Glu130-sidekjeder, Cα frosset) fra 7URH, 7USN og 3AJO med COO⁻/COOH; høyspinn (quintet) mot lavere spinn kontrollert eksplisitt; funksjonaler r²SCAN-3c, ωB97X-D3 og et hybrid-funksjonale med def2-TZVP (programvare ORCA, Psi4 eller PySCF [Ikke verifisert versjoner]); implisitt løsning som kontroll. Utdata: ΔE for vann→ligand-bytte, bindingsavstander, trinnvis dehydrering. Bruk: velg og tilpass Fe²⁺-kraftfelt (12-6-4, ladningsskalering, NBFIX) til DFT-referanser for B1. *Avgjør.* Om kraftfeltets Fe–karboksylat-affinitet avviker mer enn ca. 3–5 kcal/mol fra DFT (da må B1-resultater tolkes med forbehold eller kraftfeltet korrigeres). *Risiko.* Funksjonalavhengighet; små klynger fanger ikke protein-miljøet. *Poeng.* D=6, M=4, R=5, T=4 → G=4,75 → **5**; **V=4** (nødvendig for tillit til B1). G-sensitivitet: bare små klynger (hel dag på 4 kjerner) R=6.

**B6b – Maskinlærte potensialer.** *Status [Delvis verifisert: søkesammendrag, https://arxiv.org/abs/2506.23971; Ikke verifisert i detalj].* OMol25 inneholder biomolekyler, metallkomplekser og elektrolytter med ladning- og spinnvariasjon (ORCA 6.0.1), og UMA-familien er trent på ca. en halv milliard strukturer, men validering viser større feil for metallkomplekser (UMA-L: 3,35 meV/atom og 24,85 meV/Å på metallkompleks-valideringssettet). MACE-OFF, AIMNet2 og ANI-2x dekker etter min hukommelse ikke Fe [Ikke verifisert]; MACE-MP-0 er trent på uorganiske faste stoffer og passer ikke for vandig Fe²⁺ [Ikke verifisert]. Modeller utgitt etter juni 2026 kjenner jeg ikke. *Hva gjøres.* Kontrolltest: reproduser DFT-ΔE for [Fe(H₂O)₆]²⁺→karboksylatbytte (innen ca. 2 kcal/mol), høyspinn-ordning og Fe–O-avstander; deretter ML/MM-PMF for dehydrering i ringmodellen. *Avbryt* hvis kontrolltesten mislykkes eller spinn ikke håndteres. *Poeng.* D=3, M=2, R=2, T=3 → G=2,5 → **3**; **V=4 betinget** (ville fjerne kraftfeltavhengigheten hvis det virket; lav sannsynlighet).

---

**B7 – Blandede FTN-1:FTN-2-kanaler (heteropolymerer)**

*Spørsmål.* Gir 3:0, 2:1, 1:2 og 0:3 ulike trefoldskanaler (Asp127/Glu130-ringer med 0–3 kopier), og er effekten additiv? Firefold: 4:0, 3:1, 2:2 (naboer/overfor), 1:3, 0:4. Rapporten analyserte bare homopolymerer [Rapport I.8]. *Hva gjøres.* Start fra 8CU8 (24 kjeder i asymmetrisk enhet); parvis identitet FTN-1/FTN-2 er 132/168 (78,6 %) [hovedanalysen], så ryggradene er kompatible; mutasjon av enkeltkjeder gir blandede ringer; B3-lignende MD og, for 2:1/1:2, billig B1. *Avgjør.* Hvis én D127/E130-kopi allerede gir en brukbar bindingsring, forutsier modellen ikke-additiv hastighet og blandede skall ville maskere forskjellen i vivo. *Forutsetning.* B3/B1 pipeline; eksperimentell støtte for heteropolymerer (felles uttrykk, native MS, SEC) er den eksperimentelle agentens og ukjent for meg. *Poeng.* D=5, M=5, R=4, T=3 → G=4,25 → **4**; **V=3**.

---

**B8 – Re-analyse av D131N-strukturene 9I1C/9I1E/9I1D**

*Status.* Ikke i `20260101`-speilet (HTTP 404); eksistens ikke bekreftet (avsnitt 2). *Hva gjøres når koordinatene er hentet (RCSB/PDBe, hvis vert tillatt).* Kjør `rings.py` og prosjektets pipeline: ring-ρmin og -z, Glu134-rotamer, ioner/vann på aksen (analogt med Mg²⁺/Na⁺ i 3AJO/7A6A), flaskehals, ΔPQR-potensial. *Avgjør.* Hvis metallsted(er) på aksen finnes i villtype og mangler i D131N: direkte strukturell støtte for at ringen binder metall (Bugg 2026a: «forstyrret metallbinding» [Rapport I.6, A.3]); ingen endring: effekten er elektrostatisk/dynamisk. *Poeng.* D=3 (mangler i speilet; 6 hvis hentet), M=6, R=7, T=4 → G=5,0 → **5**; **V=4**.

---

**B9 – Støygulv for flaskehalsradius i stor skala**

*Spørsmål.* Hva er spredningen i trefolds- og firefoldsradius mellom uavhengige bestemmelser av samme protein, og ligger 0,61 mot 0,90 Å (trefold) og 0,48 mot 0,86 Å (mito mot HuHF, firefold) utenfor den? *Hva gjøres.* Bruk lista over 160 HuHF-lignende oppføringer (+ 149 L-kjede) fra `pdb_seqres` (avsnitt 2; filtrer til nominell villtype, løs oppløsning < 2,5 Å); last ned mmCIF fra speilet (ca. 300 filer, 0,3–1 GB [grovt]); bygg 24-mer med gemmi; mål per kanal på-akse fri radius og ringmetrikker (generaliser `rings.py`) i tillegg til prosjektets plan-metode. Regresjon mot metode (røntgen mot kryo-EM), oppløsning, pH, metaller (Mg/Zn/Cd/Ca), romgruppe, B-faktor, antall kjeder i asymmetrisk enhet (24-kjedes P1-oppføringer gir kanal-til-kanal-spredning som i 8CU8). Permutasjons-/z-test av FTN-1–FTN-2-differansen mot HuHF-familiens SD (forutsetter at FTN-1 har lignende støy som HuHF, ikke testbart siden det bare finnes én FTN-1-struktur). *Avgjør.* Om den statiske flaskehalsforskjellen (svak støtte [Rapport I.2]) og mito-mot-HuHF-gåten (II.7) er innenfor støy; i så fall bør B4-mito-MD ikke prioriteres. *Risiko.* Heterogent utvalg (varianter, metallløsninger, pH 9-krystaller); grov k-mer-filtrering. *Poeng.* D=5, M=6, R=6, T=5 → G=5,5 → **6**; **V=3** (rammeverk, men kvantifiserer rapportens svakeste punkt).

---

**B10 – Elastisk nettverk/normalmoder («poreånding»)**

*Kritisk vurdering.* ENM (ANM/GNM på Cα) fanger kollektive ryggradsbevegelser, ikke rotamerbyttene som styrer ringene (hodeatomenes ρmin varierer 1,4–4,6 Å i 8CU8 uten at ryggraden endres mye) og ikke hydratisering. *Hva gjøres.* Maks. en til to timer: ANM på 8CU8-Cα (3 840 noder; cutoff 10–15 Å); projiser laveste 20 moder på ring-Cα og se om trefolds-/firefoldsåpning er bundet til skallpustemoder. Sammenlign senere med B3-spredningen; forkast hvis ingen sammenheng. *Poeng.* D=6, M=6, R=7, T=2 → G=5,25 → **5**; **V=2**.

---

**B11 – To-ion/knock-on-mekanismen (avansert prøvetaking)**

*Spørsmål.* Gjør to Fe²⁺ i kanalen at det ledende ionet forlater det indre karboksylatstedet billigere (Chandramouli 2019 i froskeferritin [Delvis verifisert: søkesammendrag, https://ricerca.sns.it/handle/11384/78108]), og mangler FTN-1 det ene stedet fordi Asn127/Gln130 ikke har karboksylat? Ringene ligger 4,4–4,9 Å fra hverandre (7URH) og Mg²⁺-stedene i 3AJO 6,1 Å fra hverandre, så to ioner er geometrisk rimelig [Strukturoppslag]. *Hva gjøres.* To Fe²⁺ (+ motioner), 2D-PMF over (z₁, z₂) eller (z-sentrum, z-avstand) med well-tempered metadynamikk (flere vandrere) eller vektet ensemble (WESTPA 2.0 [Ikke verifisert]) med z for leddende ion som fremdriftskoordinat; sammenlign FTN-1, FTN-2 og HuHF; kontroller med Mg²⁺ og Zn²⁺ (E130-porten skal diskriminere [søkesammendrag]). *Avgjør.* FTN-2/HuHF: barrieren for det ledende ionet synker med ≥ 3 kcal/mol når ion nr. 2 er til stede, FTN-1 mindre enn 1: støtter to-ion-hypotesen som forklaring på 10× og D131N-effekten. Like effekt i begge: faller. *Risiko.* Ion–ion-frastøting overdrives uten polarisering (Fe–Fe 4–5 Å); metodeutvikling; svært høy kostnad. *Avhengig av* B1 (gate G3). *Poeng.* D=5, M=3, R=3, T=3 → G=3,5 → **4**; **V=6**.

---

**B12 – Fe²⁺ i firefoldskanalen (negativ kontroll og alternativ vei)**

*Spørsmål.* Kan FTN-2s videre firefoldspore (Glu166-ring, 1,24–1,69 Å) slippe gjennom Fe²⁺ og dermed være en uventet ekstra vei? Rapporten antar at trefold er eneste vei [Rapport II.1, Chandramouli 2016-sammendrag]. *Hva gjøres.* Samme protokoll som B1 i firefoldsaksen for FTN-1, FTN-2, HuHF; kalibrering med Mg²⁺ mot 3AJOs firefoldssteder (z 39,4 og 44,8; occ 0,28 og 0,34). *Avgjør.* Barriere i firefold ≫ trefold (forventet: de ytre 6–12 Å er upolare, 1,00 andel upolare atomer [Rapport tabell 16] og gir ingen ligander): bekrefter antakelsen. Barriere sammenlignbar med trefold i FTN-2 men ikke FTN-1: overraskende og forklarer 10×. *Poeng.* D=6, M=4, R=4, T=4 → G=4,5 → **5**; **V=4**.

---

**B13 – Tetthets-/multikonformerrevurdering av ringsidekjeder**

*Spørsmål.* Er Asn127/Gln130-orienteringen i 7USN entydig (rapporten: Asn127 «moderat» støtte, I.3)? I 7USN peker Asn127 OD1 mot aksen (ρ 2,0 Å, tre amid-O i trekant 3,5 Å); hvis amidet er snudd, endres ringen fra en tri-karbonyl-O til en tri-NH₂-ring, med store utslag på kationbinding. Er 8CU8s Glu131-heterogenitet (ρmin 1,4–4,6 Å) reell eller modelleringsstøy? *Hva gjøres.* Strukturfaktorer for 7USN finnes i speilet (2,7 MB); beregn kart (gemmi/REFMAC/Phenix; PDB-REDO som billig forhåndssjekk [Ikke verifisert; vert ikke testet]); sammenlign RSCC for begge amidorienteringer og for alternative Glu131-rotamerer; multikonformer-modellering (qFit [Ikke verifisert]) eller ensemblerefinement; for 8CU8 kreves EMDB-kartet (ikke i speilet). Hydrogenbindingsanalyse med Reduce-lignende flip-vurdering. *Avgjør.* Orienteringen låses før B1/B3 (eller begge testes). *Poeng.* D=5, M=4, R=6, T=4 → G=4,75 → **5**; **V=4** (forutsetning for FTN-1-modellering). G-sensitivitet: uten kart (kun modell) D=3.

---

**B14 – Mucorales M1/M2-heteromerer (triage)**

*Spørsmål.* Kan M1 (karboksylat i trefold) og M2 (hydrofobe/His/Lys-ringer, L-lignende) danne blandede 24-merer, og hva gjør det med kanalene? [Rapport I.8: hypotesen er ikke testet; M1/M2 er ikke det samme som klade I/II.] *Hva gjøres.* (1) Komplekspredikering av trimere og tetramere med blandinger (AlphaFold-Multimer, AlphaFold 3, Boltz eller tilsvarende [Ikke verifisert; krever GPU]), positiv kontroll (hest/menneske H:L-heteropolymerer) og negativ kontroll (fjernt par); rangér etter ipTM og grensesnittenergi. (2) Hvis plausible: bygg blandet 24-mer og kjør B3/B1-lett. *Risiko.* ipTM som samlingsprediktor er dårlig validert; AlphaFold-DB-monomerer har ikke relakserte grensesnitt. *Poeng.* D=5, M=5, R=6, T=3 → G=4,75 → **5**; **V=2** (ikke relevant for 10×-forskjellen).

---

**B15 – Enkel mekanistisk 1D-modell med PMF→hastighet-bro**

*Spørsmål.* Hvilken kombinasjon av innfangingsbrønn, ringbindingsenergier og dehydreringskostnad gir 10× mellom FTN-1 og FTN-2, og hvilke målinger (pH-profil, Fe²⁺:O₂, N106V-forløp) ville skille dem? *Hva gjøres.* CPU-modell: ionet beveger seg mellom tre ringsteder (z fra tabell 2.1) med elektrostatikk fra B2a (pH-avhengige ringladninger), ligandbytte-energier fra B6a og kobling til to-ion-regel; konverter PMF til rate (Smoluchowski-fangst + Kramers) og sammenlign med punkt 1.2; sensitivitetsanalyse; lag forutsigelser for log k mot pH og for blokkvarianter (avsnitt 7). *Risiko.* Mange frie parametre kan tilpasses alt; bruk som designverktøy og til å skille hva et eksperiment kan måle, ikke som bevis. *Poeng.* D=5, M=5, R=7, T=3 → G=5,0 → **5**; **V=3**.

---

## 4 Poengoversikt

| ID | Forslag | D | M | R | T | G (uavrundet → rundet) | V |
|---|---|---|---|---|---|---|---|
| B1 | Fe²⁺-PMF i trefold, ett ion | 6 | 4 | 4 | 3 | 4,25 → 4 | 6 |
| B2a | Koblet protonering: PB/MC, PROPKA-dekomposisjon, PB-ladning-av (CPU) | 6 | 5 | 6 | 4 | 5,25 → 5 | 4 |
| B2b | Konstant-pH-MD i eksplisitt vann | 4 | 3 | 3 | 3 | 3,25 → 3 | 4 |
| B3 | Likevekts-MD: radius, hydratisering, ensemble-PB | 6 | 6 | 4 | 5 | 5,25 → 5 | 4 |
| B4a | Firefold: vann/dewetting/Glu166-ring | 6 | 5 | 5 | 5 | 5,25 → 5 | 3 |
| B4b | Firefold: protonoverføring (RMD/QM-MM) | 3 | 2 | 2 | 3 | 2,5 → 3 | 2 |
| B5 | Variantblokker, låst prediksjon, retrospektiv kalibrering | 5 | 5 | 4 | 4 | 4,5 → 5 | 5 |
| B6a | DFT-klynger, kraftfelt-benchmark | 6 | 4 | 5 | 4 | 4,75 → 5 | 4 |
| B6b | ML-potensialer (UMA/OMol25-type) | 3 | 2 | 2 | 3 | 2,5 → 3 | 4 (betinget) |
| B7 | Blandede FTN-1:FTN-2-kanaler | 5 | 5 | 4 | 3 | 4,25 → 4 | 3 |
| B8 | 9I1C/9I1E/9I1D-reanalyse | 3 | 6 | 7 | 4 | 5,0 → 5 | 4 |
| B9 | Støygulv i stor skala | 5 | 6 | 6 | 5 | 5,5 → 6 | 3 |
| B10 | ENM «poreånding» | 6 | 6 | 7 | 2 | 5,25 → 5 | 2 |
| B11 | To-ion/knock-on | 5 | 3 | 3 | 3 | 3,5 → 4 | 6 |
| B12 | Fe²⁺ i firefold (negativ kontroll) | 6 | 4 | 4 | 4 | 4,5 → 5 | 4 |
| B13 | Tetthets-/multikonformerrevurdering | 5 | 4 | 6 | 4 | 4,75 → 5 | 4 |
| B14 | Mucorales M1/M2-heteromerer (triage) | 5 | 5 | 6 | 3 | 4,75 → 5 | 2 |
| B15 | 1D-mekanistisk modell + PMF→rate | 5 | 5 | 7 | 3 | 5,0 → 5 | 3 |

## 5 Hva kan gjøres uten GPU/lab først (dag 0–7)

1. **B9:** last ned og mål ca. 300 oppføringer fra speilet (liste ferdig); bestem SD for flaskehalsradius i HuHF-familien og kanal-til-kanal-spredning i P1-oppføringer. (1–2 dager.)
2. **B2a:** les `.propka`-filene i prosjektet (Glu131-hypotesen); kjør PB med brøkladninger; Glu167-ladning-av; ladning-av-skann; amidflip-sjekk for Asn127/Gln130. (1–3 dager.)
3. **B13:** hent strukturfaktorer for 7USN (og 7URH), regn kart, RSCC for Asn127/Gln130-flipper og Glu131-rotamerer; sjekk PDB-REDO. (1–2 dager.)
4. **B6a-start:** [Fe(H₂O)₆]²⁺ og de minste karboksylat-/amidklyngene på 4 kjerner; Fe²⁺-i-vann-test med utvalgte kraftfelt (216 vannmolekyler, CPU). (2–5 dager.)
5. **B15:** 1D-modell og k_D-/PMF→rate-regning; forhåndsforutsigelser for pH-profil. (1–2 dager.)
6. **B5:** lås variantblokker og `predictions_v0`; bygg systemene (7USN, 7URH, 3AJO, 8CU8, 7A6A, 3KA3, 7O6D) og kraftfeltvalg-dokument. (2–3 dager.)
7. **B8:** forsøk å hente 9I1C/D/E fra RCSB/PDBe (hvis tillatt); ellers vent. (timer.)
8. **Litteratur** (kryss: eksperimentell/litteraturagent): hent MD-protokoll (kraftfelt, ionparametre, CV-er) fra Chandramouli et al. 2016 og 2019, og tilleggsmateriale til Bugg et al. 2026a.

## 6 Anbefalt rekkefølge, minimum levedyktig sekvens og porter

**Rekkefølge.** Fase 0 (dag 0–7, CPU): punkt 1–8 over. Fase 1 (uke 1–2, én GPU): B3 og B4a, kraftfeltvalidering, B1-lett. Fase 2 (uke 3–8): B1 full med B5-kalibrering, B12, og B11 hvis G3 er bestått. Fase 3 (valgfritt): B2b, B7, B14, B4b, B6b.

**Minimum levedyktig beregningssekvens (høyst 2 uker, én GPU).**
- **Dag 0–2 (CPU):** B2a (to protoneringsscenarier), B13-sjekk, B9-opptelling, B6a-start, lås `predictions_v0`. Bygg systemer. *Gate G0:* Fe²⁺ i vannboks gir CN = 6 og Fe–O ≈ 2,1 ± 0,1 Å; avbryt og bytt kraftfelt ellers.
- **Dag 2–8 (GPU):** B3 for 7USN, 7URH og 3AJO: 1 helt skall × 100 ns og 3 subsystem-replikater × 200 ns hver. Samtidig B4a: firefold-subsystem for de tre, 2 × 200 ns (Glu166-ring ionisert mot 2/4 protonert). *Gate G1:* Cα-RMSD plateau < 2 Å, flaskehals-median innen 0,3 Å av krystallverdien, ringene beholder naboavstand ± 1 Å.
- **Dag 8–14 (GPU):** *G2:* Mg²⁺ 1D-PMF i HuHF-subsystem (30 vinduer × 10 ns): minima innen ±1,0 Å fra deponerte steder (z 48,5/54,6). Deretter B1-lett: Fe²⁺ 1D-PMF i tre subsystemer (30 vinduer × 10–15 ns, 1 replikat). *G3:* barrierestørrelse for HuHF ≲ 10 kcal/mol, og rangeringen holder i en andre protoneringstilstand.
- **Hva dette forteller.** (i) om den statiske forskjellen overlever dynamikk (B3), (ii) om firefoldsporen er våt og hvor ulik FTN-1/FTN-2 (B4a), (iii) om kraftfeltet treffer kjente metallsteder, (iv) en første, grov barriererangering som sier om B1/B11 er verdt å fortsette, (v) hvilke protoneringsantakelser som endrer bildet.
- **Avhengigheter.** G0 → G1 (stabilt system og protonering) → G2 (kraftfelt validert) → G3 (PMF konvergert og konsistent med kalibreringsvindu) → full B1/B11.

**Hva som ville få meg til å forlate et spor.**
- **B1/B11:** G2 mislykkes (Mg²⁺-steder reproduseres ikke) og ingen kraftfeltvariant fikser det i en uke; replikater avviker > 2 kcal/mol; HuHF-barriere > 12 kcal/mol uten at to-ion eller protonering forklarer det; rangeringen snur mellom kraftfelt. Da: ingen konklusjon om kanalens bidrag, flytt ressurser til B6a/B13 eller til FC-regionen.
- **B4b:** vannledningssannsynlighet < 5 %.
- **B6b:** kontrolltesten mot DFT feiler.
- **B10:** ingen sammenheng med B3-spredningen.
- **B2b:** hvis B2a viser at ringenes pKa er langt unna pH 6–7 (nøytral/ionisert uten kobling) bør dyr CpHMD ikke prioriteres.
- **B7/B14:** inntil eksperimentell støtte for heteropolymerer finnes.

## 7 Blokkvarianter og låst prediksjonsliste (utkast til `predictions_v0`)

Avstander er min. tungatomavstand til egen akse (Å) fra hovedanalysens kart og verifisert i 8CU8.

| Blokk | Posisjoner (FTN-1 → FTN-2) | Avstand til akse | Begrunnelse og prior |
|---|---|---|---|
| A0 innsnevring | N127D, Q130E | 2,9; 2,9 | rapportens kjerne; HuHF = FTN-2 ved 127 og 130; D131N-data; prior høy |
| A1 | A0 + Y128F | 7,1 | Phe i HuHF og FTN-2; 11,5 Å fra Fe; prior middels |
| E inngang | E118G; utvidet E118G + Q119N + G115S + I116T + R120H | 6,7; 7,8; 9,6; 11,2; 10,1 | rapportens inngangshypotese; kun 118 er i motivet; HuHF har Thr/Asp/Lys/Leu/Lys ved 118–120 (verken FTN-1 eller FTN-2) |
| X utgang | E135D, H139K (+ Y128F) | 9,5; 11,3 | kanalutgang mot FC (alle ≤ 12 Å fra Fe) |
| F firefold | L158V, L162V, A154V; E167H | 3,7; 3,6; 7,5; 9,4 | firefoldshypotese; HuHF = FTN-1 (Leu) ved 158/162, så lav prior for hastighet |
| C FC-nær | V22I, G60E, R104K, A105F, A108E (+ N106V) | ≤ 12 Å fra Fe | annen agent |
| S distale | øvrige 17 posisjoner | > 12 Å fra Fe og begge akser | kontroll |

**Design.** To nivåer for fem faktorer (A0, A1-tillegg Y128F, E, X, F) i FTN-1-bakgrunn: 2⁵⁻¹ = 16 kjøringer i billig skjerm (B3 + B2a); B1 for ca. 6 (A0, E, X, A0+E, A0+E+X, kanal-chimera med alle 14 posisjoner); omvendt retning i FTN-2 for de tre mest informative. Kanal-chimera FTN-1(FTN-2-kanal) tester om kanalen alene er tilstrekkelig.

**Foreløpige prediksjoner [Forslag; subjektive sannsynligheter].**
- P1: A0 i FTN-1 senker 1-ion-barrieren med ≥ 1,3 kcal/mol (0,5).
- P2: E118G endrer innfangingsbrønnens dybde med ≥ 1 kcal/mol, men ikke trangbarrieren (0,5).
- P3: F-blokken påvirker ikke Fe²⁺-PMF i trefold (0,9), men øker firefoldens vannbelegg i FTN-1 (0,6).
- P4: D131N-effekten er større i HuHF enn i mito med ≥ 1 kcal/mol (0,5).
- P5: ko-valg av ion nr. 2 senker barrieren i FTN-2/HuHF ≥ 3 kcal/mol og i FTN-1 < 1 (0,4).
- P6: Glu131-ringen forklarer ≥ 50 % av FTN-1s pH-følsomhet (0,6).
Prediksjonene er laget før kjøring; endringer føres som daterte tillegg.

## 8 Hva jeg ikke kunne verifisere

- Primærkilder: ingen primærartikkel åpnet. Chandramouli 2019, UMA/OMol25, Amber/GROMACS konstant-pH og Li–Merz 12-6-4 er bare sett i WebSearch-sammendrag (URL-er over); `www.ebi.ac.uk` ikke tilgjengelig (ENOTFOUND). Metoden i Chandramouli 2019 (kraftfelt, CV-er, simuleringslengder) kjenner jeg ikke.
- At Fe²⁺ er blant ionene med publiserte 12-6-4-parametre i aktuelle vannmodeller, og at 12-6-4 og CV-restraints støttes i `pmemd.cuda` (eller OpenMM/GROMACS).
- Alle hastighetsoverslag for MD (ns/dag), systemstørrelser utover min egen telling (ca. 62 k atomer for protein) og GPU-dager.
- D(Fe²⁺), Fe–O-lengder, vannutvekslingshastighet for Fe²⁺ (10⁶–10⁷ s⁻¹) og hydrofobe dewetting-terskler; kalibreringsvinduet (≈ 6 kcal/mol) er grovt (±3).
- ML-potensialenes grunnstoffdekning (Fe) og spinnhåndtering i detalj; modeller etter juni 2026; MACE-OFF/AIMNet2/ANI-2x-dekning (fra hukommelsen).
- PDB2PQR-protoneringstilordning ved hard terskel; PypKa, MCCE2, Karlsberg+, H++ og WESTPA 2.0 (fra hukommelsen, ikke prøvd); AlphaFold 3, Boltz og qFit; PDB-REDO.
- 9I1C/9I1D/9I1E: ikke i speilet; om IDene er riktige eller utgitt etter 1. januar 2026 er ukjent.
- Min PROPKA-kjøring er ikke rapportens pipeline (protein-only, egen PDB-skriving); Glu131-konklusjonen bør bekreftes i prosjektets `.propka`-filer.
- Strukturoppslagene bruker egen enkel på-akse-geometri, ikke prosjektets plan-metode; sammenligninger med rapportens radier er derfor bare grove.
- Antall HuHF-lignende oppføringer (160) bygger på et ikke-validert k-mer-filter; kategoriene kan inneholde varianter, fusjoner eller andre arter.

## 9 Kilder sett (søkesammendrag; sidene er ikke åpnet av meg)

- Chandramouli et al. 2019 (sammendrag): https://iris.cnr.it/handle/20.500.14243/344764 og https://ricerca.sns.it/handle/11384/78108
- UMA/OMol25: https://arxiv.org/abs/2506.23971
- Konstant-pH i GROMACS: https://arxiv.org/abs/2410.01626, https://www.mpinat.mpg.de/627830/usage
- PME-CpHMD i Amber22: https://ouci.dntb.gov.ua/works/4NrzZwY4
- 12-6-4-parametre: https://pmc.ncbi.nlm.nih.gov/articles/PMC8173364 og https://pmc.ncbi.nlm.nih.gov/articles/PMC4306492
