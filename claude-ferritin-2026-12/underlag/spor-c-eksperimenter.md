# Delanalyse C: forsøk som kan skille hypotesene, og litteraturkontroll

> **Om denne filen.** Underlag til `forskningsretninger.md` (kapittel 6, spor C, og kapittel 7). Skrevet av en underagent 18. desember 2026 i to deler (del 1: forsøk C0–C12. Del 2: litteraturverifisering av 23 påstander). Teksten er lett redigert: interne arbeidsnavn og lokale filstier er fjernet. Innholdet er ellers delanalysens eget. Her er planlegging og kildekontroll, ikke utført arbeid.
>
> **Begrepskart mot hovednotatet.**
>
> - Blokknavnene A0, A1, E, X, F, C, S og PROX kommer fra delanalyse B (avsnitt 7). I hovednotatet skrives de «blokk A0» osv., for å skille dem fra forslags-ID-ene.
> - **C3** er slått sammen med A11 (delanalyse A), og **C9** med A12. **C8** er endret etter litteraturkontrollen: R 4 → R 3.
> - «**Hovedanalysen**» viser til strukturoppslaget i kapittel 2 i hovednotatet og til `strukturoppslag/`.
> - **Poengene** her er delanalysens egne. De endelige står i `poengtabell/forslag.tsv` og i kapittel 4 i hovednotatet.
>
> **Rettelser og forbehold fra hovednotatet.**
>
> - Bou-Abdallah et al. (Zn og Tb, ITC) er fra **2003** (*J. Biol. Inorg. Chem.* 8:489–497), ikke 2008. Rettelsen er allerede gjort i teksten under.
> - **Ingen kilde er åpnet i fulltekst.** Alle «[Verifisert: sammendrag]» betyr at påstanden står i et søkesammendrag, ikke at tall og betingelser er kontrollert. De tre punktene som avviker fra rapporten (Bugg 2026b, Levi 1996 og Bou-Abdallah 2003) ble gjentatt ved et eget søk (kapittel 7.1 i hovednotatet).
> - E57A (FTN) er ikke en ren FC-død kontroll, se kapittel 7.1 punkt 3.

---

## Delanalyse C, del 1: eksperimentforslag C0–C12

*18. des. 2026. Planlegging, ikke utført arbeid. Rapporten er ikke endret.*

**Grunnlag.** «Mubarak-betingelser» = 50 mM MES pH 6,2; 150 mM NaCl; 20 °C; 2 µM skall; 48 Fe2+/skall; A310 + O2-elektrode [Rapport I.9]; avvik merkes. [V: sammendrag] = [Verifisert: kilde] på sammendragsnivå via WebSearch tidligere i økten (fulltekst ikke åpnet; se del 2). Blokknavn fra delanalyse B avsn. 7: A0 = N127D/Q130E; A1 = A0+Y128F; E = E118G (utvidet +Q119N+G115S+I116T+R120H); X = E135D/H139K; F = L158V/L162V (+A154V, E167H); C = V22I/G60E/R104K/A105F/A108E; S = 17 distale; PROX = A1+E+X+F+C (19 posisjoner).
**Poeng.** G = snitt(D,M,R,T) uavrundet -> rundet (.5 opp); P = G(rundet) x V; fase 0 = dag 0-14 uten GPU/lab, 1 = uke 2-8, 2 = måneder med porter, 3 = høy risiko. Baseline: samarbeidslab med uttrykk/rensing, anaerob håndtering og stoppstrøm. Uten lab-partner faller alle våte forslag til G ≈ 2; stoppstrøm in-house gir ca. +0,25-0,5 på G for C1, C3-C7.
**Felles kontroller.** Villtype FTN-1/FTN-2 hver dag; HuHF (rask) og HuHF D131N (mangler rask fase [V: sammendrag, Bugg 2026a]); uten protein (autooksidasjon); FC-død variant (E58K/H61G, analog til HuHF E62K+H65G [V: sammendrag, Bou-Abdallah 2002]); ≥ 3 uavhengige batcher x 3 tekniske; kodede prøver; analyseplan fastlagt på forhånd. Fe2+ i ≤ 1 mM HCl (ca. -0,03 pH etter 1:1 i 25 mM MES [Avledet]), ferrozin-kalibrert; ingen fosfat/citrat. Autooksidasjon øker bratt med pH og avhenger av buffer (MES/HEPES langsommere, fosfat raskere [V: sammendrag; primærkilder ikke åpnet]).
**Heuristikk (hovedanalysens PDB-konsensus, ikke evidens).** FTN-1 har sjeldneste rest ved 23 av 36 forskjeller, FTN-2 ved 9. FTN-1: sjeldne G60, N127, Y128, Q130, R104. FTN-2: sjeldne V158/V162 (HuHF Leu/Leu er like rask [Rapport II.9]) og G118/N119. Rekkefølge i C2: C, A0/A1, X først; E deretter; F sist.

### Forslag

**C0 Baseline-QC (H-ARTEFACT-testen; port før alt annet).**
*Spm:* Er 10x reproduserbar side om side, uavhengig av samling, aktiv fraksjon, jern, konsentrasjon, buffer og autooksidasjon?
*Design:* FTN-1, FTN-2 (+ HuHF) uttrykt/renset parallelt, ≥ 3 batcher. SEC-MALS (eller nativ MS/masse-fotometri), DSF, intakt masse; jern per skall (ICP-MS, ellers ferrozin etter syre) + Cu/Zn/Mn; konsentrasjon: ε280 fra sekvens + aminosyreanalyse (netto -1 Tyr i FTN-2 [Avledet fra differansekartet]); aktivt-sete-titrering (DFP-amplitude/Fe-binding mot Fe/skall, jf. C1, C7); A310 ved 48 Fe/skall; pH 6,2/6,5/7,0; MES mot MOPS; sluttpH målt.
*Avgjør:* ART forkastes ved gap ≥ 4x i ≥ 2 batcher med lik samling og aktiv fraksjon; ART støttes ved gap < 3x, batchavhengighet eller ulik aktiv fraksjon (normaliser per aktivt FC). Skiller ikke ENTRY/FOUR/FC/REL.
*Forut.:* sekvenser (UniProt/PDB), gensyntese, lab for uttrykk, SEC-MALS, ICP-MS; Mubarak-SI i fase 0. *Risiko:* «apo» bare nominelt (ett Fe per FC modellert, okkupans 0,80/0,50/0,50 i 7URH/8CU8/7USN [Strukturoppslag]); batchvariasjon.
*Poeng:* D4 M6 R4 T6 -> G 5,00 -> 5; V4; P=20; fase 1 (skrivebordsdel i 0).

**C1 Lastserie 12, 24, 48, 96, 192 Fe2+/skall.**
*Spm:* Er forskjellen en første-lasting-effekt, eller vokser den med lasting? Hvordan går Fe2+:O2 fra 2:1 mot 4:1?
*Design:* 2 µM skall; A310 (1 ms-1000 s), O2 (elektrode/optisk), peroksid (katalase, O2-gjenvinning), Fe2+-forbruk (ferrozin-quench); DFP (ca. 650 nm) i egne kjøringer ved 5 µM skall (ε650 liten, ca. 10^3 M-1 cm-1 [Ikke verifisert]); andre-runde (2 x 48) etter plateau. 192 Fe/skall krever 96-192 µM O2 av ca. 0,25-0,28 mM [Ikke verifisert]: O2-mettet buffer ved behov. ε310 per Fe: 2430 (FTN-1) mot 2670 (FTN-2) [Rapport I.9]: korriger (9,9 %).
*Kritikk av «48 = 2 per FC, så 10x gjelder første lasting»:* aritmetikken stemmer [Avledet] og passer med at de første 48 Fe(II)/molekyl bindes og oksideres i dinukleære sentre [V: sammendrag, kilde uidentifisert]. Men (i) 48 er kapasitet, ikke belegg: ITC på HuHF ga bare ca. 12 Fe2+/skall ved pH 6,51 mot 24 ved pH 7,0-7,5 [V: sammendrag, Bou-Abdallah 2002], så ved pH 6,2 er FC ufullstendig besatt, og ulik Fe2+-affinitet (FC) kan se ut som ulik hastighet; (ii) bolus og stokastisk fylling: det raske proteinet kan starte omløp før alt Fe2+ er bundet; (iii) A310 teller også Fe(III) som sitter i FC; frigjøring (REL) vises først over 48 Fe/skall og i sen fase (N106V avviker først etter 10 s [Rapport I.9]); (iv) 4:1 speiler mineraloverflate og H2O2-forbruk. «Første lasting» er en testbar prediksjon, ikke et gitt.
*Avgjør:* k2/k1 konstant ved ≤ 48 -> tidlig trinn (ENTRY eller FC; skilles av C4/C7); vokser med last, eller andre-runde kollapser i ett protein -> REL; [Hypotese] vokser med last pga. mer H+ -> FOUR; gap < 3x -> ART.
*Forut.:* C0. *Risiko:* O2-utarming, Fe3+-autokatalyse, turbiditet, H2O2-sidereaksjoner, ε310 avhenger av hydrolysegrad.
*Poeng:* D4 M6 R4 T5 -> 4,75 -> 5; V5; P=25; fase 1.

**C2 Variantpanel i blokker, stoppstrøm under Mubarak-betingelser.**
*Spm:* Hvilken blokk bærer 10x? Lokaliser før enkeltpunkt.
*Design:* FTN-1 + FTN-2-rester: A0, E118G, Y128F (A1), E-utvidet, X, C, F; lukkekonstrukter PROX (19) og S (17); omvendt i FTN-2 (FTN-1-rester). Minimum ca. 18 konstrukter, ca. 25-30 med par og «alle-unntatt-én» (rapportens liste dekker bare 5 av 36 forskjeller). Hver konstrukt: SEC (24-mer?), DSF, jern/aktiv fraksjon (C0). Avlesning: A310 ved 48 og 24 Fe/skall (Fe2+-start), redningsandel f = Δlog10(k)/1; responderende konstrukter videre i C1, C3, C6, C7.
*Avgjør:* A0/A1/X-gevinst f ≥ 0,4 (og omvendt tap) -> ENTRY; C-gevinst -> FC eller REL (skilles av DFP og sen fase; G60E ligger på kavitetssiden, 104/105/108 på yttersiden av Fe [Strukturoppslag, hovedanalysen]); F-gevinst -> FOUR; PROX f ≥ 0,7 uten enkeltblokk ≥ 0,4 -> fordelt/additivt; PROX og omvendt PROX f < 0,3 -> S eller ART (kjør S, C10, C0 på nytt); gevinst ≠ tap -> epistase.
*Forut.:* C0 (gap reproduseres); gensyntese (grovt 1-5 kEUR for 10-12 gener [Ikke verifisert]); samling per konstrukt. *Risiko:* grensesnittposisjoner (104, 127, 130, 135, 154, 158, 162) kan forstyrre samling; epistase; A105F/Y128F i feil bakgrunn.
*Poeng:* D3 M5 R2 T6 -> 4,00 -> 4; V7; P=28; fase 2 (bestilling i fase 1).

**C3 Asn106-serie.**
*Spm:* Hva gjør Asn106 (identisk i begge; Val i 31 av 41 H-lignende klynger, Asn i 5 [hovedanalysen])? Styres det av naboene 104/105/108?
*Geometri:* Asn106 ligger på yttersiden av Fe (4,0 Å, retningscos -0,95 bort fra hulrommet), mens His61, Glu57, Glu136, Glu60 ligger på kavitetssiden [Strukturoppslag, hovedanalysen]. Mine ND2-Fe: 2,44/3,20/3,81 Å (7URH/8CU8/7USN). Asn106 som «stasjon» på veien FC -> hulrom (Mubaraks forslag [V: sammendrag]) er derfor geometrisk lite sannsynlig [Hypotese]; mer sannsynlig andre-skall-kjemi (H-binding, protonoverføring, vei bort fra hulrommet) -> FC; N106V-avviket etter 10 s kan da skyldes endret FC-regenerering.
*Design:* N106V/A/D/Q/L/S i FTN-2 (N106V gjentas under identiske betingelser) og i FTN-1; FTN-1 + R104K/A105F/A108E (+ N106V); A310 0,1-300 s, 48 og 192 Fe/skall; DFP (C1), D2O (C6), Fe2+-affinitet (C7).
*Avgjør:* effekt på DFP-dannelse/-forfall, affinitet eller SIE -> FC; bare sen fase/andre-runde -> REL (eller FC-regenerering); effekt bare i FTN-2 og flyttet av 104/105/108 -> kontekstavhengig FC; ingen effekt -> ENTRY/FOUR uten rolle.
*Forut.:* C0; MD fra Asn106-agenten prioriterer N106X. *Risiko:* sen fase overlapper mineral-autokatalyse; ND2/OD1 kan være byttet (Fe-okkupans 0,80 i 7URH).
*Poeng:* D3 M5 R3 T4 -> 3,75 -> 4; V6; P=24; fase 2.

**C4 Heteropolymer-titrering (hovedanalysens idé).**
*Spm:* Sitter hastighetsforskjellen i hver underenhets FC, eller i kanalen som tre (trefold) eller fire (firefold) underenheter danner? Hver underenhet har én FC, én trefoldskanal (8 x 3) og én firefoldskanal (6 x 4) [Avledet fra symmetri].
*Design:* hybridskall med FTN-2-andel f = 0, 0,25, 0,5, 0,75, 1 (+ 0,9). (i) Dissosiasjon av rene proteiner (syre pH ca. 2 eller urea), blanding ved definert f, reassosiasjon ved pH-hopp til 7-8 (at begge reassosierer er [Ikke verifisert]); (ii) alternativt sam-uttrykk fra to plasmider (f vanskelig å styre). Kontroller: f = 0 og 1 gjennom samme syresyklus; **fysisk blanding** (ingen dissosiasjon) ved samme f = referanse for «ingen hybridisering». **Tilfeldig samling** (binomial: P(n) = C(24,n) f^n (1-f)^(24-n)) verifiseres med IEX/nativ PAGE/IEF eller to ortogonale etiketter (His/Strep) og sekvensiell pull-down; nativ MS skiller trolig ikke blandede skall (masseforskjell ikke beregnet). Stoppstrøm, Mubarak-betingelser: globalt to-eksponentielt med faste k1 (f = 0) og k2 (f = 1); amplituden A(f) av rask fase er hovedavlesning, initialrate sekundært.

| Modell | A(f) | rate ved f=0,25 / 0,5 / 0,75 (FTN-1 = 1, FTN-2 = 10) |
|---|---|---|
| FC-begrenset (eller additivt kanalbidrag) | f | 3,3 / 5,5 / 7,8 |
| trefold, tregeste medlem begrenser | f^3 | 1,1 / 2,1 / 4,8 |
| firefold, tregeste medlem begrenser | f^4 | 1,0 / 1,6 / 3,9 |
| trefold, raskeste medlem nok | 1-(1-f)^3 | 6,2 / 8,9 / 9,9 |
| både FC og kanal | produkt, binomial summering (skript) | mellom |

*Avgjør:* lineær A(f) -> hver FC for seg (H-FC; REL i den grad den sitter i underenheten); konveks f^3 -> kanalbegrenset trefold (**H-ENTRY**); f^4 -> H-FOURFOLD; konkav -> ett raskt medlem er nok (ENTRY); steilere enn f^4 -> skallnivå, kooperativ nukleasjon (REL). Modellene skiller seg > 2x ved f = 0,5 og 0,75, mer enn antatt variasjon (ca. 20-30 % [Ikke verifisert]). f^3 og f^4 skilles dårlig: bruk C2 (F-blokk) for trefold mot firefold.
*Forut.:* C0; reassosiasjon; ortogonal verifisering. *Risiko:* (a) **segregering** gir A(f) = f i alle modeller og ligner FC-begrenset, så fysisk-blanding-kontrollen og binomial-testen er avgjørende; (b) syresyklus skader protein; (c) heterogene skall gir flerfasekurver; (d) heteropolymerer in vivo ikke påvist [Ikke verifisert].
*Poeng:* D3 M3 R3 T5 -> 3,50 -> 4; V6; P=24; fase 2.

**C5 Direkte innpassasjemål.**
*Spm:* Passerer Fe2+ skallet ulikt raskt, uavhengig av oksidasjon?
*Design:* (A, billig surrogat, kan i fase 1) Fe2+ bindes anaerobt (aldringstid 5 s-30 min), så O2-puls i stoppstrøm: DFP-/A310-amplitude mot aldringstid = Fe2+-levering til FC uten fargestoff. (B) Fe2+-følsom indikator (slukkbar fluorofor, f.eks. calcein eller Mn2+-slukket fura-2 [Ikke verifisert her]) innkapslet i apoferritin ved syredissosiasjon/reassosiasjon; FC-inaktive bakgrunner H61A, E58A/H61A eller E58K/H61G. NB: E57A er trolig ikke FC-død: HuHF E61A (= FTN E57) beholdt rask oksidasjon [V: sammendrag, Bugg 2026b], mens frosk E57A reduserte DFP [V: sammendrag, Behera og Theil 2014]; verifiser FC-død ved at rask fase og DFP forsvinner. Anaerobt, 2-20 Fe/skall, Mubarak-buffer.
*Avgjør:* innleveringstid ca. 10x lengre i FTN-1 og flyttet av A0/E/X -> ENTRY; lik innstrømning -> ENTRY forkastes; ulik reassosiering/indikatorlekkasje -> ART.
*Risiko:* indikatoren binder innvendig eller Fe3+; indre Fe-seter (E60, E136) fanger også Fe2+; reassosiering uprøvd for FTN.
*Poeng:* D2 M2 R2 T3 -> 2,25 -> 2; V6; P=12; fase 3 (trinn A fase 1).

**C6 Protonfrigjøring og D2O-isotopeffekt.**
*Spm:* Er protonoverføring/-utstrømning hastighetsbegrensende (firefold som protonkjede [V: sammendrag, Takahashi og Kuyucak]) eller del av FC-kjemien?
*Design:* stoppstrøm med pH-indikator i svak buffer (0,5-2 mM MES; indikator med pKa nær 6,2 [Ikke verifisert]), kalibrert in situ; H+/Fe og lag mot A310/DFP; bufferserie 5-100 mM ved konstant ionestyrke; D2O 0-90 % (pD = pH-måler + 0,40 [Ikke verifisert]) på DFP-dannelse, -forfall og sen fase, proton-inventar hvis SIE ≥ 2; WT, F, A0, C, N106X, FC-død. Alternativ: pH-stat.
*Avgjør:* SIE ≥ 2 og bufferavhengighet på sen fase, H+ som henger etter og følger F -> FOUR; SIE på DFP-forfall som følger C/N106X -> FC; SIE ≈ 1 og viskositetsfølsomhet -> ENTRY (diffusjon); ingen av delene -> REL/ART.
*Forut.:* stoppstrøm; C2 for F og A0. *Risiko:* Fe3+-hydrolyse gir H+ i løsning; svak buffer endrer kjemien; spektral overlapp med 310/650 nm; autooksidasjon også isotopfølsom; lav prior for F.
*Poeng:* D4 M4 R3 T4 -> 3,75 -> 4; V5; P=20; fase 2.

**C7 Fe2+-binding og -oksidasjon i FC (anaerob titrering, ITC), inkl. N106-variantene.**
*Spm:* Har FC ulik Fe2+-affinitet/støkiometri ved pH 6,2, eller ulik O2-reaksjon fra forhåndsbundet Fe2+?
*Design:* anaerob ITC (3-5 µM skall, Fe2+ 1-2 mM, 20-25 °C, MES/MOPS pH 6,2/6,5/7,0, 150 mM NaCl; blindtitreringer; FC-død): n, Kd, ΔH (HuHF-anker: n ≈ 12 ved pH 6,51, ≈ 24 ved 7,04-7,5 [V: sammendrag, Bou-Abdallah 2002]). O2-start: Fe2+ bundet anaerobt, så O2-puls: DFP-k og -amplitude mot Fe/skall. Konstrukter: WT, N106X, C (G60E, R104K/A105F/A108E).
*Avgjør:* ulik Kd/n eller ulik O2-start-rate -> FC; lik O2-start men ulik Fe2+-start -> ENTRY (levering); n < 24 -> ART (aktiv fraksjon).
*Forut.:* anaerob ITC eller hanskeboks; C0. *Risiko:* hydrolysevarme, spor-O2, bufferprotonering (to buffere); bare ett Fe per FC modellert -> to-sete-modell dårlig bestemt.
*Poeng:* D4 M3 R4 T4 -> 3,75 -> 4; V5; P=20; fase 1 (WT), varianter fase 2.

**C8 Kanalspesifikke blokkere og sonder (Zn2+, Tb3+).**
*Status:* brukt på ferritin: Zn(II)/Tb(III) binder sterkt i trefoldskanalene (ett sterkt sete per kanal i HuHF) og svakere andre steder, og kanalbesatt metall blokkerer det meste av Fe(II)-tilgangen til FC [V: søkesammendrag, Bou-Abdallah et al. 2003, JBIC 8:489-497; "2008" tidligere her er rettet, se del 2]; Tb3+-binding i kanalmutanter [V: sammendrag, Levi 1996]. Zn2+/Tb3+ binder også FC-lignende seter i andre ferritinlignende proteiner (Dps, P. furiosus) [V: søkesammendrag, del 2], så "kanalspesifikk" er ikke gitt. Fulltekst ikke åpnet.
*Design:* IC50 for Zn2+/Tb3+ (0,1-100 µM) mot 48 Fe/skall-raten i FTN-1/-2, A0/E/X-konstrukter, FC-død bakgrunn; Mn2+ som ikke-oksiderbar erstatning (ICP/EPR).
*Avgjør:* sterk kanalbinding i FTN-2 (D127/E130), svak i FTN-1 (N/Q), og IC50 flytter seg med A0 -> ENTRY (fangst); lik IC50 -> fangstversjonen av ENTRY svekkes.
*Risiko:* binder også FC; blandet hemming; metallforurensning; Tb-luminescens trenger aromat i nærheten (Y128F-forskjell). *Forut.:* C0.
*Poeng:* D4 M5 R4 T3 -> 4,00 -> 4; V3; P=12; fase 1.

**C9 Struktur med Fe-belastning (krystall eller kryo-EM, tidsoppløst).**
*Design:* gjenskap 7URH/7USN-krystaller; anaerob Fe2+/Mn2+-bløtlegging (1 min, 20 min, 1 t; så O2), anomale data over K-kanten (design som Pozzi 2015 for frosk M og Bugg 2026b for HuHF [V: sammendrag]); alternativt kryo-EM (som 8CU8) av Fe-lastet apo. Sammenlign okkupans i A/B-sete, ekstra seter ved Glu57/Glu60/Glu136, kanalseter og Asn106-miljø.
*Avgjør:* B-sete/geometri -> FC; ekstra indre seter ved G60E-regionen -> REL; ulike kanalseter -> ENTRY; FOUR: ingen.
*Risiko:* beamtime; krystaller tåler kanskje ikke bløtlegging; pakking kan blokkere kanaler; Fe-okkupans bare 0,5-0,8 i dag.
*Poeng:* D3 M3 R2 T5 -> 3,25 -> 3; V5; P=15; fase 3.

**C10 HDX-MS: dynamikk i FTN-1 og FTN-2, apo og Fe-belastet.**
*Design:* WT FTN-1/FTN-2 (+ 2-3 nøkkelkonstrukter), pD 6,2, 20 °C, 10 s-4 t; peptider for 3F (115-131), 4F (154-167), FC (57-61, 100-110); apo mot Fe2+ anaerobt (eller Mn2+/FC-død mot oksidasjon).
*Avgjør:* høyere utveksling ved kanalsegment i ett protein som følger blokken -> ENTRY/FOUR (dynamikk); FC-segment -> FC; globalt -> S (H-DIST).
*Risiko:* peptiddekning i 24-mer, små forskjeller, Fe-induserte artefakter. *Forut.:* HDX-fasilitet; C0.
*Poeng:* D4 M4 R3 T4 -> 3,75 -> 4; V4; P=16; fase 2.

**C11 Revers retning: Fe-frigjøring.**
*Spm:* Følger frigjøring fra lastet kjerne (48 og 500 Fe/skall dannet under Mubarak-betingelser) samme rangering?
*Design:* reduksjon (askorbat/ditionitt) med Fe2+-chelator (bipyridyl/ferrozin), A520/A562 over tid; FC-død og blokkvarianter; kjernestørrelse kontrollert.
*Avgjør:* rate som følger A0/X -> kanal (ENTRY; reversibilitet bare delvis); følger C -> REL; lik -> ingen informasjon.
*Risiko:* avhenger av kjernestørrelse/krystallinitet; reduksjon går ikke nødvendigvis via samme vei; svak kobling til foroverkinetikk. *Forut.:* C0.
*Poeng:* D3 M5 R4 T3 -> 3,75 -> 4; V3; P=12; fase 2.

**C12 Chaperone-levering (PCBP-lignende) [Ikke verifisert].**
*Spm:* Overtar kanalen/FC Fe2+ fra en jernchaperon annerledes enn fra fritt Fe2+, og endrer det 10x? PCBP1 som ferritin-chaperon og et C. elegans-homolog er [Ikke verifisert] (del 2).
*Design:* rekombinant chaperon (human PCBP1 eller ormehomolog) lastet med Fe2+ (ligand, f.eks. GSH [Ikke verifisert]) mot fritt Fe2+, apo-FTN-1/-2 under Mubarak-betingelser, anaerobt; A310, O2.
*Avgjør:* gapet endres med leveringsmodus -> ENTRY (inngangsgrensesnitt); uendret -> FC/REL.
*Risiko:* ukjent mekanisme; chaperon-ferritin-binding in vitro ikke bekreftet; ligandartefakter. *Forut.:* rekombinant chaperon.
*Poeng:* D2 M2 R3 T2 -> 2,25 -> 2; V3; P=6; fase 3.

### Poengtabell

| ID | D | M | R | T | G uavr. -> rundet | V | P=GxV | fase |
|---|---|---|---|---|---|---|---|---|
| C0 | 4 | 6 | 4 | 6 | 5,00 -> 5 | 4 | 20 | 1 |
| C1 | 4 | 6 | 4 | 5 | 4,75 -> 5 | 5 | 25 | 1 |
| C2 | 3 | 5 | 2 | 6 | 4,00 -> 4 | 7 | 28 | 2 |
| C3 | 3 | 5 | 3 | 4 | 3,75 -> 4 | 6 | 24 | 2 |
| C4 | 3 | 3 | 3 | 5 | 3,50 -> 4 | 6 | 24 | 2 |
| C5 | 2 | 2 | 2 | 3 | 2,25 -> 2 | 6 | 12 | 3 (A: 1) |
| C6 | 4 | 4 | 3 | 4 | 3,75 -> 4 | 5 | 20 | 2 |
| C7 | 4 | 3 | 4 | 4 | 3,75 -> 4 | 5 | 20 | 1-2 |
| C8 | 4 | 5 | 4 | 3 | 4,00 -> 4 | 3 | 12 | 1 |
| C9 | 3 | 3 | 2 | 5 | 3,25 -> 3 | 5 | 15 | 3 |
| C10 | 4 | 4 | 3 | 4 | 3,75 -> 4 | 4 | 16 | 2 |
| C11 | 3 | 5 | 4 | 3 | 3,75 -> 4 | 3 | 12 | 2 |
| C12 | 2 | 2 | 3 | 2 | 2,25 -> 2 | 3 | 6 | 3 |

C0 er en port, ikke en prioritet etter P. Fase 0 (dag 0-14, uten lab): Mubarak-SI («10x»-definisjon, N106V-kurver, protokoll); lås konstruktmatrisen (C2, C3) og forhåndsregistrer f-terskler og A(f)-modellene i C4 (binomial-simulering); kontaktnettverk mellom de 36 differerende restene; bufferregneark; avklar lab/stoppstrøm/ITC/SEC-MALS og bestill gener.

### Beslutningsmatrise (forsøk x hypoteser)

++ = skiller (ulikt forventet utfall); + = støtter/svekker delvis; 0 = ingen informasjon; (P) = forutsetning.

| Forsøk | ENTRY | FOUR | FC | REL | ART |
|---|---|---|---|---|---|
| C0 baseline-QC | 0 | 0 | 0 | 0 | ++ (P) |
| C1 lastserie | + | + | + | ++ | + |
| C2 blokkpanel | ++ (A0, A1, X) | ++ (F) | ++ (C) | + (C: G60E) | ++ (ingen blokk redder) |
| C3 Asn106-serie | 0 | 0 | ++ | ++ | 0 |
| C4 heteropolymer | ++ (f^3, konkav) | + (f^4) | ++ (lineær) | + (skallnivå) | + (segregering) |
| C5 innpassasje | ++ | 0 | 0 | 0 | + |
| C6 H+ og D2O | + (SIE ≈ 1) | ++ | + | 0 | 0 |
| C7 FC-binding/ITC | + (O2-start lik) | 0 | ++ | 0 | + (n < 24) |
| C8 Zn2+/Tb3+ | + | 0 | + | 0 | 0 |
| C9 struktur + Fe | + | 0 | + | + | 0 |
| C10 HDX-MS | + | + | + | 0 | 0 (S: ++) |
| C11 Fe-frigjøring | + | 0 | 0 | + | 0 |
| C12 chaperon | + | 0 | 0 | 0 | 0 |

---

## Delanalyse C, del 2: litteraturverifisering

2026-12-18. Hører til del 1 (C0–C12). Rapporten kanaler-i-ferritin.md er lest og ikke endret.

### 1. Hva som faktisk ble åpnet (les først)

- **Ingen kilde er åpnet i fulltekst, og ingen kildeside er hentet direkte.** WebFetch ga ENOTFOUND (host utenfor tillatt nett) for pubs.rsc.org, pmc.ncbi.nlm.nih.gov, findanexpert.unimelb.edu.au og ueaeprints.uea.ac.uk (fire kall sendt samtidig i denne omgangen), og tidligere for www.ebi.ac.uk og minerva-access.unimelb.edu.au. Jeg stoppet da WebFetch og brukte ikke Bash mot nye verter. Fulltekstkontroll krever at disse vertene tillates i sesjonens nettverksinnstillinger.
- **SS = søkesammendrag:** tekst WebSearch-verktøyet gjengir fra treffsidene. SS-sitat = ordrett sammendragstekst i anførselstegn slik verktøyet viser den (ikke selv sammenlignet med siden). SS-parafrase = bare verktøyets omtale. 16 WebSearch i denne omgangen, ca. 39 i oppdraget totalt. URL-er er uten https://.
- Verifisert: **Ja** = påstanden står i det SS viser. **Delvis** = deler, eller bare sekundært. **Nei** = ikke sett. Tall og betingelser fra rapportens tabell 13 er Nei når SS ikke viser dem. De kan være riktige, for rapporten leste fulltekst av Mubarak 2023 og Bugg 2026a.

### 2. Verifikasjonstabell (bokstav = punkt i hovedanalysens liste)

| Påstand | Kilde | Hva åpnet | Verifisert | Merknad |
|---|---|---|---|---|
| (a) Mubarak et al. 2023, Biochemistry 62(9):1484-1496, doi 10.1021/acs.biochem.3c00005: FTN-2 ca. 10x raskere enn FTN-1, identiske FC-seter; forklaring i tre- og firefoldskanalene, FTN-2 bredere trefoldsinngang; PDB 7URH (FTN-2), 7USN (FTN-1) | findanexpert.unimelb.edu.au/scholarlywork/1768964-biochemical-characterization-of-caenorhabditis-elegans-ferritins; rcsb.org/structure/7USN | SS-sitat | Ja | «FTN-2 is shown to react approximately 10 times faster than FTN-1, with L-type ferritin character over longer time periods»; «differences in the three- and four-fold channels». Uklart hvilket protein «L-type-karakter» gjelder. «Mer markert ladningsgradient» bare i tidligere SS-parafrase. |
| (a) Asn106 (Val hos de fleste arter inkl. HuHF). N106V i FTN-2 senker reaktiviteten over lange tider. Forfatterne foreslår Asn106 i jerntransport fra FC til hulrommet | samme | SS-sitat | Ja | «By replacing this Asn residue with a Val in FTN-2, we show that the reactivity decreases over long timescales». Rapportens tidspunkter (lik villtype ved 2 s, avvik etter 10 s) er ikke sett. |
| (a) Betingelser: 50 mM MES pH 6,2, 150 mM NaCl, 20 °C, 2 µM protein, 48 Fe2+/skall; A310 og O2-elektrode; ε310 2430/2670; Fe2+:O2 2:1 til 4:1 | ingen metodetekst funnet | SS | Nei | Bare metodene (røntgen, kryo-EM, TEM, DLS, O2-elektrode, UV-vis) er bekreftet. Tallene er [Rapport], ikke kontrollert. |
| (b) Bugg et al. 2026a, Dalton Trans. 55(17):6844-6853, doi 10.1039/d5dt02739j: D131N opphever raskt Fe2+-opptak i HuHF, mindre i mitokondrieferritin | pubs.rsc.org/en/content/articlehtml/2026/dt/d5dt02739j (ENOTFOUND) | SS-sitat (to søk) | Ja | «rapid Fe2+ uptake was abolished in the D131N variant of H-chain ferritin, but less severely impacted in the equivalent variant of mitochondrial ferritin». Sidetall og DOI fra rapporten og tidligere SS. |
| (b) k = (7,9 ± 0,4)e5 (HuHF) og (4,4 ± 0,1)e5 M-1 s-1 (mito) ved pH 6,5, 25 °C; strukturer 9I1C, 9I1E, 9I1D | samme; rcsb.org (ikke sjekket nå) | SS viser ingen tall; tidligere SS ga PDB 9HYC, 9I19, 9I1A-9I1F | Nei (k); delvis (PDB) | Tallene står bare i rapportens tabell 13. Rapportens ID-er ligger innenfor tidligere SS-intervall; variant-tilordning ikke kontrollert. |
| (c) Bugg et al. 2026b (Angew. Chem. Int. Ed.), tidsoppløst krystallografi, anaerob Fe2+-bundet HuHF + O2: tre ekstra Fe-seter utover de to FC-setene, alle med Glu61. E61A fjerner dem og **lar Fe2+-oksidasjonen være upåvirket**, men Fe3+-overføring ut av FC og kjernemineralisering er sterkt svekket | ueaeprints.uea.ac.uk/id/eprint/103033/ (ENOTFOUND); research-portal.uea.ac.uk/en/publications/ferritin-iron-mineralisation-route-of-fesup3sup-transfer-from-the/ | SS-sitat (seter, E61A); SS-parafrase (kinetikk; samme innhold i to søk) | Ja | «each involving Glu61 as a coordinating residue». Avvik: rapportens tabell 13 og A.3 utelater at oksidasjonen er upåvirket. Se 3. |
| (c) Status og ID-er: «in press», akseptert manuskript under embargo til mai 2027; RCSB oppgir Angew. Chem. Int. Ed. 65: e1203843, doi 10.1002/anie.1203843; PDB 28JY, 28JZ, 28KA, 28KB, 28KC, 28LZ | rcsb.org/structure/28KA (også /28JY, /28KB, /28KC, /28LZ); UEA-eprint | SS-parafrase (RCSB- og UEA-treff) | Delvis | DOI-strengen er den RCSB oppgir (samsvar med A.3), men ser uvanlig ut. At doi.org løser den, er ikke sjekket. 28JZ er nevnt i SS uten egen RCSB-side. |
| (d) Behera og Theil 2014, PNAS 111:7925-7930: E57A og E136A (froske-M) senker DFP-dannelse (kcat, kcat/Km), DFP-nedbrytning og mineralakkumulering; metning krever mer Fe2+; E57/E136 som relé fra kanal til FC | pmc.ncbi.nlm.nih.gov/articles/PMC4050572 (ENOTFOUND) | SS-sitat | Ja | Tallverdier, betingelser og nummereringsnøkkel ikke sett (Nei). Rapportens tabell 13 stemmer kvalitativt. |
| (d)/(c) Spenning: froske-M E57 tilsvarer HuHF E61 [Avledet: FTN/M-nummer = HuHF minus 4 fra FC til trefoldskanal]. E57A svekker DFP (Behera), men HuHF E61A lar Fe2+-oksidasjonen være upåvirket (Bugg 2026b) | begge over | SS | Delvis | Kan skyldes ulike proteiner, avlesning (650 nm DFP mot samlet oksidasjon) og betingelser [Hypotese]. E57A er ingen ren kontroll i noen retning. |
| (e) Takahashi og Kuyucak 2003, Biophys. J. 84(4):2256-2263: trefoldskanalen er Fe2+-veien; enverdige ioner passerer, toverdige i poren bremser (kalsiumkanal-lignende); firefoldskanalen blokkerer praktisk talt alle kationer, kanskje unntatt protoner («proton wire») | pmc.ncbi.nlm.nih.gov/articles/PMC1302792; researchportalplus.anu.edu.au/en/publications/functional-properties-of-threefold-and-fourfold-channels-in-ferri/ | SS-sitat | Ja | Rene elektrostatikkberegninger; protonkjeden er et forslag, ikke målt. Rapportens DOI ikke sjekket. |
| (f) Chandramouli et al. 2016, J. Biol. Chem.: MD, setespesifikk mutagenese og kinetikk på bullfrog H'-ferritin; C3 er eneste jernpermeable kanal i virveldyrferritiner | pmc.ncbi.nlm.nih.gov/articles/PMC5207259 | SS-sitat | Delvis | Varianter ifølge SS: E130A (C3SM), D127A/E130A/S131A (C3TM), en sur C4-variant. Målte størrelser og effekter ikke sett. Bind/sider/DOI (rapporten: 291:25617-25628) ikke kontrollert. |
| (f) Chandramouli et al. 2019: beregnet Fe2+, Mg2+ og Zn2+ gjennom C3 i bullfrog H'; Fe2+-ledning krever to ioner i kanalen; E130-innsnevringen er elektrostatisk anker og kan være selektivitetsport | flore.unifi.it/handle/2158/1080534; ricerca.sns.it/handle/11384/78108 (uklart hvilke treff som er 2016/2019) | SS-sitat | Ja (innhold); Nei (tidsskrift) | Forfattere ifølge SS: Chandramouli, Del Galdo, Mancini, Barone. Rapportens BBA Gen. Subj. 1863:472-480 er ikke bekreftet. Rene beregninger. |
| (g) Levi et al. 1996, Biochem. J. 317(Pt 2):467-473, doi 10.1042/bj3170467: D131 og E134 erstattet med Ala+Ala eller Ile+Phe i varianter med aktivt og inaktivt FC; begge reduserer jernopptak fra Fe(II) og fra Fe(III)-sitrat med askorbat; Cys130/His118-substitusjon senker Tb-binding og jerninkorporering; permeabilitet ser ikke ut til å avhenge av hydrofilisiteten i innsnevringen | pmc.ncbi.nlm.nih.gov/articles/PMC1217510 (identitet utledet av verktøyets omtale) | SS-sitat | Ja | Avvik: rapportens A.3 sier at sammendraget ikke oppgir restene. SS siterer «substituted with Ala and Ala or with Ile and Phe». Det støtter D131A/E134A i tabell 13 som ett av to sett. «Omtrent halvert» er rapportens lesning, ikke i dagens SS. |
| (h) Bou-Abdallah et al. 2003, J. Biol. Inorg. Chem. 8(4):489-497, doi 10.1007/s00775-003-0455-6 (ITC): ett sterkt Zn/Tb-sete i hver av HuHFs åtte trefoldskanaler pluss svakere seter; L-kjede like sterke kanalseter, færre svake; kanalbesatt metall blokkerer mesteparten av jerntilgangen til FC | researchconnect.suny.edu/en/publications/defining-metal-ion-inhibitor-interactions-with-recombinant-human-/ | SS-parafrase | Ja | RETTELSE: del 1 hadde «2008, tidsskrift ikke bekreftet» (nå rettet). Hvilke «svake seter» som menes (FC?), står ikke i SS. |
| (h) Zn2+/Tb3+ er ikke generelt kanalspesifikke: Macara 1973 (apoferritin, Zn2+ konkurrerer ved lavt substrat); Dps (Zn og Tb binder i FC); P. furiosus (ett Zn i FC stopper nesten oksidasjonen). Ingen data for FTN-1/FTN-2 | research.utu.fi/converis/portal/detail/Publication/36169595; link.springer.com/article/10.1007/s00775-010-0682-6 | SS-parafrase | Delvis | Primærkildene ikke åpnet, andre proteiner. For C8 kreves FC-døde kontroller. Ingen forventet IC50 kan oppgis. |
| (i) PCBP1 er cytosolsk jernchaperon for ferritin (Shi et al., Science 2008): økt jernlasting i gjær, binder ferritin og jern, tap reduserer ferritinjern. PCBP2 også; PCBP1/2 samimmunutfelles med ferritin; alle PCBP kan ha aktiviteten (Leidgens et al. 2013, J. Biol. Chem.) | digitalcommons.wayne.edu/med_biochem/8; jci.org/references/scholar/35412/B16; pubmed.ncbi.nlm.nih.gov/23640898/ | SS-parafrase | Ja | Bare pattedyrceller og gjær. Bind/sider for Shi ikke sett. Ingen data om levering via trefoldskanal eller til FTN. |
| (i) C. elegans-homolog av PCBP1 som ferritinchaperon | - | SS: tre søk, to spesifikke | Nei | Ingen treff på ormehomolog. Neste steg (WormBase/UniProt) ikke forsøkt: ukjent om vertene er tillatt. C12 forblir [Ikke verifisert]. |
| (j) HIF-1 undertrykker ftn-1 og ftn-2 ved jernmangel via IDE (63 bp, to GATA-motiver); GATA-faktoren ELT-2 trengs for tarmuttrykk; begge gener induseres av jern (Romney et al., PLoS Genet. 2011). Hypoksi øker ftn-1 i tarm via nevro-intestinal akse | pmc.ncbi.nlm.nih.gov/articles/PMC3240588; doaj.org/article/e977223e42b1412db692b3eeb97a28a4; doaj.org/article/4dd1a5e166244a33aa3f7bac630103c3 | SS-sitat (IDE, HIF-1); SS-parafrase (ELT-2, akse) | Ja (Romney); delvis (akse) | Forfattere og tidsskrift for «neuro-intestinal axis» ikke sett. Ikke relevant for in vitro-kinetikken. |
| (j) ftn-1 hovedsakelig i tarm; ftn-2 i mange celletyper (tarm, hypoderm, svelg, kroppsmuskel), også konstitutivt | frontiersin.org/articles/10.3389/fphar.2014.00113/full (uklart om SS stammer herfra) | SS-parafrase | Delvis | Sekundærkilde; Kim et al. 2004 bare nevnt som referanse. Begge uttrykkes i tarm. |
| (j) FTN-1 og FTN-2 danner hybridskall in vivo | - | SS (flere søk) | Nei | Verken støtte eller avkreftelse funnet. C4 tester en mulig, ikke dokumentert situasjon. |
| (tillegg) Pozzi et al. 2015, Acta Cryst. D 71:941-953 (PMID 25849404): froske-M-krystaller frosset etter ulike tider med jern(II)-salt; anomal diffraksjon viser Fe2+ i enzymsetene og ulike Fe2+-koordinasjoner i både tre- og firefoldskanalene | research.uniupo.it/en/publications/time-lapse-anomalous-x-ray-diffraction-shows-how-fesup2sup-substr/ | SS-parafrase | Ja | SS sier «ferrous salt»; Mn2+ ikke sett. PDB-tilordning (4LPJ, 4LYU, 6I36, 4MY7, 4MKU) ikke kontrollert. Ikke sitert i rapporten. |
| (tillegg) Turano et al. 2010, PNAS 107(2):545-550 (PMID 20018746), «NMR reveals pathway for ferric mineral precursors to the central cavity of ferritin»: åtte jernioner fyller en ca. 20 Å lang kanal fra FC til hulromsutgangen, inne i firehelixbunten; ferrimultimere | pmc.ncbi.nlm.nih.gov/articles/PMC2818911; pubmed.gov/20018746 | SS-sitat | Ja | Gjelder Fe(III)-veien FC til hulrom, ikke Fe2+-inngang. Proteinart står ikke i SS. Ikke sitert i rapporten. |
| (tillegg) Bou-Abdallah et al. 2002, Biochemistry 41:11184 (ITC): ca. 12 Fe2+/skall ved pH 6,51 mot 24 ved pH 7,04-7,5; E62K+H65G fjerner FC-binding. Bertini et al. 2012 (JACS 134:6169-6176); Laghaei, Evans og Coalson 2013 (Proteins 81:1042-1050) | researchconnect.suny.edu/en/publications/ferrous-ion-binding-to-recombinant-human-h-chain-ferritin-an-isot/ | tidligere SS; i dag bare tittelen | Delvis | Tallene brukes i del 1 C1/C7 mot «48 Fe2+ = 2 per FC» og er ikke kontrollert på nytt. Bertini/Laghaei: eksistens og hovedinnhold bare fra tidligere SS. |

### 3. Konsekvenser for C0-C12 (alt er slutninger fra SS, ikke fulltekst)

1. **C5, C7, C3 (bakgrunner).** E57A/E58A er ikke ren «FC-død» (d/c). Bruk H61A, E58A/H61A eller E58K/H61G, og mål restaktivitet i C0/C7 før bruk.
2. **C2, C3 (ordning).** Levi: å fjerne begge innsnevringskarboksylatene i HuHF ga omtrent halvering [Rapport] under ukjente betingelser. Hvis FTN-1 (N127/Q130) tilsvarer «uten» og FTN-2 (D/E) «med», er ladningseffekten alene av størrelsesorden 2x, ikke 10x [Avledet, svak: annet protein, ukjent pH og jernbelastning; lav pH kan forsterke]. Det støtter å ha FC-blokken C og bro-blokken X tidlig i C2 sammen med A0, og ikke anta at trefoldsladning alene bærer 10x. Ikke bevis.
3. **C2, C3 (kanalvarianter).** Chandramouli 2016 hadde E130A og D127A/E130A/S131A i bullfrog. Hvis nummereringen er lik FTN [Avledet], er dette motstykket til FTN-2 E130Q og D127N. Sammenlign med deres kinetikk når fulltekst er tilgjengelig.
4. **C8.** Zn2+/Tb3+ er kanalbindere i HuHF, men ikke kanalspesifikke generelt (h). Behold FC-døde kontroller og ITC. Chandramouli 2019 har beregnet Zn2+ i C3, så resultatet kan sammenlignes. R kan falle fra 4 til 3; G går da fra 4,00 til 3,75 og forblir 4 etter avrunding.
5. **C9, C10 (H-FOURFOLD).** Pozzi 2015 viste Fe2+-koordinasjon også i firefoldskanalene i krystall. «Ugjennomtrengelig» (Takahashi, Chandramouli 2016) bygger på beregning og delvis mutagenese. H-FOURFOLD kan ikke avskrives på det grunnlaget. Registrer Fe i firefoldskanalen i C9.
6. **C3, C9, C11 (Asn106).** Turano 2010 (Fe3+-vei ca. 20 Å inne i firehelixbunten) og Bugg 2026b (Glu61-seter) peker på en vei på hulromssiden. Det er forenlig med hovedanalysens geometri (Asn106 på ytterside) og svekker «stasjon»-tolkningen, men Mubarak-forslaget kan gjelde indirekte, for eksempel via hydrogenbindinger [Hypotese]. Avgjøres av N106X (C3) og Fe3+-overføring (C11).
7. **C1.** «L-type-karakter over lengre tid» (a) peker mot sen fase som del av forskjellen. Registrer A310 og DFP over minutter, ikke bare første sekund.
8. **C4.** Ingen belegg for FTN-1/FTN-2-hybrider, men begge uttrykkes i tarm (j). C4 beholdes (G 4), fysiologisk relevans er ukjent.
9. **C12.** Bare pattedyrdata; ormehomolog ikke funnet. G forblir 2.

### 4. Hva jeg ikke kunne verifisere

- Fulltekst for noen kilde (seks verter avvist, avsnitt 1).
- **Mubarak 2023:** metoder og betingelser (MES pH 6,2, 20 °C, 2 µM, 48 Fe2+), N106V-tidspunktene (2 s/10 s), hastighetskonstanter i SI, hvilket protein «L-type-karakter» gjelder, ladningsgradienten.
- **Bugg 2026a:** k-verdier og betingelser (pH 6,5, 25 °C), PDB-tilordning, om den raske fasen mangler helt.
- **Bugg 2026b:** alt utover sammendraget (embargo), og om «oksidasjon upåvirket» gjelder DFP (650 nm) eller bare samlet Fe2+-forbruk.
- **Behera og Theil 2014:** tall, betingelser, nummering. **Levi 1996:** «omtrent halvert», betingelser, hvilket sett (Ala/Ala eller Ile/Phe) som gir hva.
- **Takahashi og Kuyucak:** DOI. **Chandramouli 2016:** målte kinetiske størrelser, effekter, bind/sider/DOI. **Chandramouli 2019:** tidsskrift, bind, sider.
- **Zn2+/Tb3+:** Ki/IC50, støkiometri, hva de «svake setene» er, alle data for FTN eller ormeferritiner.
- **PCBP:** ormehomolog; om levering skjer via trefoldskanal; Shi 2008 bind/sider.
- **C. elegans:** primærdata for ekspresjonsmønster (Kim et al. 2004 bare via sekundærkilde), forfattere og tidsskrift for «neuro-intestinal axis», hybridskall in vivo.
- **Pozzi 2015:** metall i de anomale dataene og PDB-tilordning. **Turano 2010:** proteinart. **Bertini 2012 og Laghaei 2013:** innhold utover tidligere SS.
