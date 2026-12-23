# Forskningsretninger etter «Kanaler i ferritin»

*Brainstorm, gjennomførbarhetsvurdering og anbefalt startrekkefølge. 18. desember 2026. Utkast til diskusjon. Rapporten `kanaler-i-ferritin.md` (17. desember 2026) er ikke endret.*

## Kort oppsummering

**Utgangspunktet.** Rapporten finner at statiske beregninger av tre- og firefoldskanalene ikke forklarer hvorfor FTN-2 oksiderer Fe²⁺ omtrent ti ganger raskere enn FTN-1 ved 48 Fe²⁺ per skall (pH 6,2), selv om ferroksidaseligandene er identiske. Dette notatet foreslår videre retninger, vurderer hver av dem på gjennomførbarhet (D, M, R og T, 1–7) og verdi (V, 1–7), og anbefaler hva som bør startes først. Det er **53 forslag i sju spor**: A Asn106 (statisk re-sjekk, QM og MD), B kanaler og protonering, C forsøk, D sekvens og evolusjon, E Mucorales, F metode og G divergente ideer.

**Hva et oppslag i deponerte modeller viser** (kapittel 2, alt **[Strukturoppslag]**):

- FTN-1 og FTN-2 skiller seg på 36 av 168 posisjoner. Rapportens motiver dekker fem av dem. Åtte ligger mellom kanalutløpet og ferroksidasesenteret (FC), og rapporten har dem ikke med i motivene.
- Asn106 ligger bak Fe sett fra hulrommet (3,8 Å lenger ut radielt, 19,7 Å fra trefoldsaksen). Den ligger verken på inngangsruten (kanal → FC) eller på utgangsruten (FC → hulrom). Avstanden ND2···Fe er 2,44 Å i alle seks kjeder av 7URH, men amidet kan være snudd, og tettheten er ikke undersøkt.
- Et Mg-bundet vann i HuHF (3AJO) sitter i samme posisjon som ND2, men ikke i 7A6A (Na⁺ i stedet for Mg²⁺).
- Glu60 (Gly i FTN-1) peker mot hulrommet og er en kandidat for overføring av Fe³⁺.
- HuHF har FTN-2-resten på 10 av 30 pålitelig tilordnede forskjeller og FTN-1-resten på bare to (Leu158 og Leu162). Firefoldsblokken alene forklarer derfor lite, siden HuHF er like rask som FTN-2.

**Om Asn106, retning og rolle** (spor A og C3). Delanalysen rangerer syv mulige roller (Tabell 11). Høyest står at Asn106 tuner FC som andre skall eller svak ligand (subjektiv prior 0,30). Forfatternes forslag, at Asn106 er en stasjon for Fe³⁺ på veien FC → hulrom, har prior 0,15 og er i spenning med geometrien. En tilgangsvei fra yttersiden (grop, vann, proton) har også 0,15. **MD kan ikke alene avgjøre «retning»**: spontan Fe²⁺-passasje er sjelden på ns–µs, og Fe³⁺-frigjøring tar sekunder. MD kan gjøre en minimal kampanje (A5: seks systemer × tre replikater × 100–200 ns, 5–20 GPU-døgn, grovt) og, etter porter, frienergiprofiler for innløp og utgang (A8). Det som veier tyngst, er forsøk: N106-serien med utgangsrute-kontrollene E57A og E136A (C3).

**Anbefalt start** (kapittel 5):

| Når | Hva |
|---|---|
| Uke 0–2, uten GPU og lab | Lås prediksjonene (F3, B5). Les N106V-primærdata (fortegn og størrelse på avviket). D1, A2, A1, D2 og B2a (rimelige analyser av data som finnes). B8 og B9. Avklar samarbeidslab og bestill gener |
| Uke 2–8, med samarbeidslab | C0 (er ti ganger reproduserbart?), deretter C1 (lastserie) og C3 (Asn106-serien) |
| Uke 2–8, én GPU | A5 (minimal FC-dimer-MD) og B3 og B4a (kanal-MD), etter at struktur og kraftfelt er validert (porter 2–4) |
| Måneder, med porter | C2 (blokkpanel), C4 (hybridskall), B1 og B11 (PMF), A6, A8 og A10 |

**Forbehold.**

- Poengene er skjønn (±1 på hver delskår), og rangeringen etter P er en pekepinn (§3 og kapittel 8).
- Strukturoppslaget er statisk. Elektrontettheten er ikke undersøkt, og Asn106–Fe-kontakten kan være en modelleringsartefakt.
- Delanalysene A, B og C er lest og redigert, men ikke gjentatt, bortsett fra det som er merket som kontrollert (vedlegg B). Verktøyverdier (kraftfelt, GPU-døgn, DFT-terskler) og alle sannsynligheter er fra hukommelse eller subjektive.
- Ingen kilde er åpnet i fulltekst. Fire avvik fra rapporten er funnet på sammendragsnivå og må kontrolleres mot fulltekst (§7.1): Bugg 2026b (E61A lar Fe²⁺-oksidasjonen være upåvirket), Levi 1996 (sammendraget oppgir restene), E57A er ikke en ren FC-død kontroll, og Zn/Tb-artikkelen er fra 2003.

## Innhold

1. Utgangspunkt: hva rapporten lar stå åpent
2. Foreløpig strukturoppslag
3. Slik er forslagene vurdert
4. Oversikt over forslagene
5. Anbefalt startrekkefølge, porter og stoppkriterier
6. Forslagene per spor (A–G)
7. Litteraturkontroll og åpne punkter
8. Begrensninger

Vedlegg A (alle 36 forskjeller), B (delanalysene), C (filer og reproduksjon). Skript og utdata ligger i `strukturoppslag/`, delanalysene i `underlag/` og poengtabellen i `poengtabell/`.

**Evidensmerker** står i §3.4. De viktigste er **[Rapport]** (sitert uten egen kontroll), **[Strukturoppslag]** (lest av deponerte koordinater), **[Avledet]** (regnet ut fra kjente tall), **[Verifisert: sammendrag]**, **[Ikke verifisert]**, **[Forslag]** og **[Hypotese]**. Henvisninger som «rapp. I.9» gjelder avsnitt i rapporten, og «§2.3» gjelder avsnitt i dette notatet.

## 1 Utgangspunkt: hva rapporten lar stå åpent

Rapportens hovedresultat er negativt. De statiske beregningene av trefolds- og firefoldskanalene forklarer ikke at FTN-2 oksiderer Fe²⁺ omtrent ti ganger raskere enn FTN-1 ved 48 Fe²⁺ per skall, selv om ferroksidaseligandene er identiske (rapp. III.2). Rapporten lister gjenstående arbeid i III.3. Dette notatet bygger på den listen, men ordner den etter hvilken forklaring hvert forslag kan skille fra de andre.

To avledede observasjoner påvirker valget av forsøk.

- Et H-type 24-mer har 24 ferroksidasesentre (FC), så 48 Fe²⁺ per skall tilsvarer to Fe per FC **[Avledet]**. Det gjør det rimelig at ti ganger-forskjellen i hovedsak gjelder første lasting og oksidasjon av hvert FC og ikke gjentatt omsetning. Det er imidlertid en prediksjon som kan testes og ikke et gitt: 48 er kapasitet og ikke belegg (anaerob ITC på HuHF skal ha gitt bare om lag 12 bundne Fe²⁺ per skall ved pH 6,5 mot om lag 24 ved pH 7,0–7,5, **[Ikke verifisert]**, delanalyse C leste bare sammendraget), jernet kan fylle skallene ujevnt, og A310 teller også Fe(III) som sitter i FC. Lastserier med flere Fe per skall kan skille regimene (forslag C1).
- Rapporten ber selv om en liste over alle forskjeller mellom FTN-1 og FTN-2 (I.4, «Gjenstår»). Den finnes nå i vedlegg A, og den viser at åtte forskjeller ligger mellom kanalutløpet og FC, et område rapporten ikke har analysert (§2.3).

**Tabell 1.** Fem forklaringsfamilier. «Støtte» og «motstrid» er hentet fra rapporten (henvisning «rapp.») eller fra strukturoppslaget i kapittel 2 (henvisning «§»).

| Hypotese | Påstand | Støtte | Motstrid og hull | Hva avgjør |
|---|---|---|---|---|
| **H-ENTRY** (trefold) | Innpassasje og delvis dehydrering av Fe²⁺ i trefoldskanalen begrenser FTN-1 | D131N fjerner den raske fasen i HuHF (rapp. I.9). FTN-1 har amidene Asn127 og Gln130 der FTN-2 og HuHF har karboksylater, og Glu118 der FTN-2 har Gly118 (rapp. I.4). Inngangen er bredere i FTN-2 (rapp. III.1). FTN-1s rester er sjeldne i PDB: Asn127 (4 av 41 klynger), Tyr128 (2), Gln130 (1) (§2.4) | Gjennomsnittspotensialet følger ikke hastighetene (rapp. III.2, punkt 1). Forskjellen i flaskehalsradius er ikke større enn variasjonen mellom modeller av samme protein (rapp. III.2, punkt 3). D131N har mindre effekt i mitokondrieferritin, som har samme karboksylatpar (rapp. I.9). Ingen direkte transportmåling | Trefoldsvarianter og blokkvarianter under like betingelser. MD med eksplisitt vann og PMF. Konstant-pH-beregninger. Direkte mål for innpassasje |
| **H-FOURFOLD** | Utstrømming av protoner eller vann gjennom firefoldsporen begrenser FTN-1 (Leu158/Leu162 mot Val158/Val162) | Den best støttede geometriforskjellen: 0,67 Å i FTN-1 mot 1,16 og 1,56 Å i de to FTN-2-modellene (rapp. II.2, tab. 15). Takahashi og Kuyucak (2003) foreslo en protonkjede (rapp. II.9) | HuHF har Leu/Leu og en trangere pore enn FTN-2 (0,86 mot 1,14 Å), men er like rask (rapp. II.9). Ingen sammenhengende vannkjede i noen struktur (rapp. II.3, tab. 18). Ingen kinetikkdata for firefold. Val158 og Val162 er sjeldne blant H-lignende ferritiner, så de er ikke nødvendige for rask oksidasjon (§2.4) | L158V/L162V og V158L/V162L under like betingelser. Protonfrigjøring. MD av vannbesetting |
| **H-FC** (første trinn i FC) | Forskjeller i andreskallet rundt FC endrer Fe-binding, O₂-reaksjon eller dannelse av den diferriske peroksoforløperen | FTN-1 og FTN-2 skiller seg ved V22I, G60E, R104K, A105F og A108E innen 12 Å fra Fe (§2.3). ND2 er den Asn106-atomen som ligger nærmest Fe i alle tre FTN-modellene (2,4–4,5 Å) (§2.5). FTN-1 har uvanlige Gly60 og Arg104 (§2.4) | Ingen kinetikkdata for disse posisjonene. N106V følger villtypen ved 2 s, så de første trinnene er trolig lite berørt (rapp. I.9) | Blokkvariant for FC-skallet og enkeltvarianter (G60E, R104K, A105F, A108E, N106X). MD av FC. Tidsoppløst spektroskopi av diferrisk peroksoforløper |
| **H-RELEASE** | Overføring av Fe³⁺ fra FC til hulrommet og kjernedannelse er hastighetsbegrensende i senere faser | N106V avviker først etter 10 s (rapp. I.9). E61A i HuHF (tilsvarer FTN Glu57) svekker overføringen av Fe³⁺ og mineraliseringen, mens Fe²⁺-oksidasjonen er upåvirket (Bugg et al. 2026b, bare sammendrag lest, **[Verifisert: sammendrag]**). Rapporten nevner bare første halvdel (rapp. tab. 2 og 13). Karboksylater mellom kanalutløpet og FC er nødvendige (Behera og Theil 2014, sammendrag). FTN-1 mangler Glu60, en hulromsvendt karboksylat 11 Å fra Fe (§2.6) | Ved to Fe per FC kreves neppe gjentatt omsetning **[Avledet]**, så frigjøring forklarer trolig ikke hastigheten for de første 48 Fe²⁺ alene. Asn106 ligger på yttersiden av Fe og ikke mot hulrommet (§2.5) | Lastserier med mer Fe per skall. Forfall av peroksoforløperen og senere faser i A₃₁₀. MD og PMF langs FC → hulrom. Tidsoppløst krystallografi |
| **H-ARTEFACT** | Forskjellen skyldes samlingstilstand, aktiv fraksjon, jerninnhold, buffer, pH, O₂ eller autooksidasjon | Mubarak et al. (2023) målte begge proteinene under samme betingelser (rapp. tab. 13), noe som taler mot en ren betingelsesforskjell | Rapporten drøfter ikke aktiv fraksjon, jerninnhold, samlingstilstand eller autooksidasjon (søk i teksten ga ingen treff). Mubarak et al. (2023) er lest uten tilleggsmateriale | SEC-MALS eller nativ MS, jerninnhold, aktivsetetitrering, parallell preparering av nye batcher |

Hypotesene utelukker ikke hverandre, og flere kan bidra samtidig. Målet for de første forslagene er derfor å finne ut hvor man skal lete, ikke å bekrefte én hypotese.

## 2 Foreløpig strukturoppslag

Rapporten bygger på prosjektets egne beregninger og har ikke gjort nye strukturberegninger (rapp. «Grunnlag og avgrensning»). Den sammenligner bare kanalrestene og har ingen full liste over forskjellene mellom FTN-1 og FTN-2. For å kunne vurdere forslagene gjorde jeg derfor et avgrenset oppslag i deponerte koordinater og sekvenser. Alle tall i dette avsnittet er **[Strukturoppslag]**: de er lest direkte av deponerte modeller eller sekvenser med gemmi, numpy og Biopython. Jeg har ikke bygd modeller, regnet elektrostatikk eller kjørt dynamikk. Skript og tabeller ligger i `strukturoppslag/` (vedlegg C), og konserveringsanalysen ga identisk resultat ved en ny kjøring.

### 2.1 Data og avgrensning

- Strukturene er de samme som i rapporten (7URH, 8CU8, 7USN, 3AJO og 7A6A). I tillegg brukte jeg åtte ferritiner fra andre arter til sammenligning (2JD6, 3E6R, 3OJ5, 3R2H, 3VNX, 4ZLW, 7U5L og 9BXP). Alt er hentet fra et PDB-speil med datostempel 1. januar 2026.
- Sekvensgrunnlaget er `pdb_seqres` fra samme speil. Jeg tok med kjeder med 120–260 rester og et navn som inneholder «ferritin», «bacterioferritin» eller «ftn». Det ga 5289 kjeder, 329 unike sekvenser, 230 med minst 30 % identitet til FTN-2 og minst 120 alignerte posisjoner, 52 klynger ved 95 % identitet og 41 klynger med H-lignende ferroksidasesenter (minst 6 av 7 rester lik EYEEHEQ).
- Hver struktur er én statisk modell. FTN-1 er representert ved én struktur (7USN). Bare ett Fe per underenhet er modellert (A-setet), med okkupans 0,5–0,8.
- De 24 kjedene i 8CU8 er praktisk talt identiske kopier (Cα-RMSD høyst 0,015 Å, og ferroksidasesenteret og Asn106 er like innen 0,003 Å). Unntakene er Glu131 i trefoldskanalen, som er modellert i tre konformasjoner (fire kjeder som kjede A, 18 med 2,7 Å forskjell og to med 2,5 Å), og Asp127 i kjede P (1,1 Å). Variasjonen mellom kanalene i 8CU8 er altså modelleringsvariasjon og ikke uavhengige målinger.
- PDB er skjevt utvalgt (mye menneske, hest, mus og bakterier). Antall klynger sier derfor noe om hva som er vanlig i PDB, ikke i ferritinfamilien.

### 2.2 Nummerering og ferroksidasesenter

Rapportens nummerering stemmer. FTN-nummeret er HuHF-nummeret minus 4 langs veien fra ferroksidasesenteret gjennom trefoldskanalen og minus 7 i firefoldsområdet. Ligandene i ferroksidasesenteret er Glu23, Tyr30, Glu57, Glu58, His61, Glu103 og Gln137 (HuHF 27, 34, 61, 62, 65, 107 og 141), identiske i FTN-1 og FTN-2. Den samme nummereringen gir Asn106 i begge rundormproteinene og Val110 i HuHF.

### 2.3 Alle 36 forskjeller mellom FTN-1 og FTN-2

FTN-1 og FTN-2 har 132 av 168 identiske rester (78,6 %), altså 36 forskjeller. FTN-2 og HuHF har 104 av 168 identiske rester (61,9 %), som stemmer med rapportens 61 %. Jeg delte forskjellene inn etter avstanden fra Fe og fra kanalens akse i 8CU8 (terskel 12 Å). Tabell 2 gir antallet per blokk, og hele listen står i vedlegg A (Tabell A1).

**Tabell 2.** Forskjellene mellom FTN-1 og FTN-2 etter plassering.

| Blokk | Forskjeller (FTN-1→FTN-2) | Antall | I rapportens motiv? |
|---|---|---|---|
| FC-skall (≤ 12 Å fra Fe) | V22I, G60E, R104K, A105F, A108E | 5 | Nei |
| Bro (≤ 12 Å fra både Fe og trefoldsaksen) | Y128F, E135D, H139K | 3 | Nei |
| Trefold (≤ 12 Å fra aksen) | G115S, I116T, E118G, Q119N, R120H, N127D, Q130E | 7 | Delvis (118, 127, 130) |
| Firefold (≤ 12 Å fra aksen) | A154V, L158V, L162V, E167H | 4 | Delvis (158, 162) |
| Distale | D10S, A35F, H36Y, I42V, R45P, I68V, A70N, V71L, A77V, M78L, N80D, K86N, V92A, E94K, Y147M, I148V, I151L | 17 | Nei |

Tre trekk er viktige for valget av forslag.

1. **Rapportens motiver omfatter fem av de 36 forskjellene** (118, 127, 130, 158 og 162). Ytterligere seks ligger innen 12 Å fra en kanalakse (115, 116, 119, 120, 154 og 167), og åtte ligger mellom kanalutløpet og ferroksidasesenteret (FC-skall og bro). Rapporten ber selv om en slik liste (I.4, «Gjenstår») og peker på trinnene etter innpassasjen som mulig forklaring (III.2, punkt 4 og siste avsnitt).
2. **HuHF har sjelden en annen rest enn FTN-2 nær kanalutløpet og ferroksidasesenteret.** På de 30 forskjellene der tilordningen mot HuHF er pålitelig, har HuHF samme rest som FTN-2 på 10 posisjoner og samme rest som FTN-1 på to (Leu158 og Leu162 i firefoldsområdet). På de 18 øvrige har HuHF en tredje rest. I FC-skallet, broen og trefoldsblokken har HuHF FTN-2-resten ved G60E (HuHF Glu64), R104K, N127D, Y128F og Q130E. Tilordningen mot HuHF er upålitelig for FTN 136–157 og for posisjon 167, så de seks forskjellene der er holdt utenfor tellingen.
3. **Firefoldsområdet har flere forskjeller enn Leu/Val.** Posisjon 167 (Glu i FTN-1, His i FTN-2) ligger 9 Å fra firefoldsaksen. Rapporten finner at de øvrige ladningene gir −142 mV i FTN-1 og −53 mV i FTN-2 ved posisjon 166, og at restene bak forskjellen ikke er identifisert (II.3). Glu167 er en kandidat for dette **[Hypotese]**. Oppslaget viser bare plasseringen og ikke bidraget (forslag B5).

### 2.4 Hva er vanlig i PDB? Konsensus på de 36 posisjonene

For hver forskjell talte jeg de 41 H-lignende klyngene (se avsnitt 2.1). FTN-1 og FTN-2 inngår selv i tellingen. Dette er en grov prior og ikke evidens, siden utvalget er skjevt og klyngenes representanter kan være varianter.

- **FTN-1-resten er sjeldnere enn FTN-2-resten på 23 av 36 posisjoner**, FTN-2-resten er sjeldnere på ni, og fire er like. Nær ferroksidasesenteret og trefoldskanalens utløp er FTN-1-restene uvanlige: Gly60 (to av 41 klynger, mot Glu i 28), Arg104 (5 mot Lys i 26), Asn127 (4 mot Asp i 29), Tyr128 (2 mot Phe i 30), Gln130 (1 mot Glu i 28) og His139 (1, mot Glu i 19 og Lys i 12).
- **FTN-2s sjeldne rester ligger i firefoldsområdet og ved trefoldsinngangen:** Val158 (2 klynger mot Leu i 19), Val162 (1 mot Leu i 19), Gly118 (1 av 41) og Asn119 (1 av 41). HuHF har Leu på 158 og 162, men er like rask som FTN-2. Det svekker firefoldsblokken som eneste forklaring, uten å utelukke den.
- **Asn106 er selv uvanlig.** Blant de 41 klyngene har 31 Val (som HuHF), 5 Asn, 3 Ile og 2 Thr. Asn106 finnes i FTN-1 og FTN-2, i to kiselalgeferritiner fra *Pseudo-nitzschia multiseries* (3E6R og 4ZLW) og i ferritinet fra grønnalgen *Ulva pertusa* (3VNX). Hvorfor Asn forekommer her, er ikke undersøkt.

### 2.5 Asn106 i de deponerte modellene

Rapporten sier at Asn106 ligger 18–20 Å fra trefoldsaksen og utenfor kanalveggen, og at forfatterne foreslår at resten deltar i transporten av jern fra ferroksidasesenteret til hulrommet (rapp. I.1 og III.2, punkt 4). Koordinatene gir et mer spesifikt bilde (Tabell 3).

**Tabell 3.** Avstand fra Fe til Asn106 i kjede A.

| Struktur | Fe-okkupans | ND2–Fe (Å) | OD1–Fe (Å) | Merknad |
|---|---|---|---|---|
| 7URH (FTN-2, røntgen) | 0,80 | 2,44 | 3,78 | Fe ligert av Glu23, Glu58 og His61 (2,03–2,20 Å) |
| 8CU8 (FTN-2, kryo-EM) | 0,50 | 3,20 / 4,45 | 4,89 / 6,54 | To alternative posisjoner (A / B) |
| 7USN (FTN-1, røntgen) | 0,50 | 3,81 | 5,55 | Fe ligert av Glu23, Glu58 og His61 (1,86–2,18 Å) |

- **ND2 er nærmere Fe enn OD1 i alle tre modellene.** Det er uvanlig for et amid som ikke er ligand, fordi oksygenet normalt ville vende mot et metallion. Avstanden i 7URH (2,44 Å) er så kort at den enten er en svak Fe–N-kontakt, en feilorientert amidgruppe (omvendt Asn-flipp) eller et signal fra en nærliggende vannposisjon. Dette kan avgjøres med tettheten og med en kontroll av hydrogenbindingsnettverket (forslag A1 og A2).
- **I HuHF sitter et vann der FTN-2 har amidnitrogenet, men bare når metallet er Mg²⁺.** Etter superponering av Cα innen 14 Å fra Fe (55 ankere, RMSD 0,3 Å) ligger det Mg-bundne vannet HOH279 i 3AJO 1,09 Å fra ND2-posisjonen i 7URH, og Val110 CG1 ligger 0,72 Å fra OD1-posisjonen. I 7A6A (kryo-EM, 1,15 Å, Na⁺ i sted A) ligger nærmeste vann 3,26 Å fra ND2-posisjonen. Vannet i den sjette koordinasjonsposisjonen følger altså metalltilstanden og er ikke generelt for HuHF. N106V er derfor en nesten isosterisk endring fra polar til apolar sidekjede, men om et vann kommer inn i posisjonen i FTN-2 N106V, er et spørsmål for MD og tetthet (A2 og A5).
- **Asn106 ligger bak Fe sett fra hulrommet.** I 8CU8 ligger amidgruppen 3,8 Å lenger ut fra kapselsenteret enn Fe (radiell avstand 53,6 mot 49,8 Å), og vinkelen mellom retningen Fe→Asn106 og retningen Fe→kapselsenter er nesten 180° (cosinus −0,95). Gruppen er 19,7 Å fra trefoldsaksen, noe som stemmer med rapportens 18–20 Å. Den ligger altså ikke langs veien fra trefoldskanalens utløp inn til Fe, og heller ikke mellom Fe og hulrommet.
- **Nabolaget skiller FTN-1 fra FTN-2.** Lys104, Phe105 og Glu108 i FTN-2 har Arg104, Ala105 og Ala108 i FTN-1. De ligger 9–15 Å fra Fe på utsiden av setet. En variant som N106V undersøker dermed en rest i to ulike omgivelser, og det kan forklare hvorfor effekten er kontekstavhengig.
- **Retningen «Asn106 deltar i transporten mot hulrommet» har dermed ikke støtte i geometrien alene.** Mer forenlige roller er andreskalls hydrogenbinding til ligandene (for eksempel NH···O til Glu), stabilisering av vann eller O₂-tilgang fra yttersiden, eller en protonrelé. Alle disse er **[Hypotese]**. Forbeholdene er at modellene viser ett Fe per underenhet, at oksidasjonstilstanden i krystallene ikke er klar, og at forfatternes forslag kan gjelde en annen konformasjon.

### 2.6 Glu60: en hulromsvendt karboksylat som FTN-1 mangler

Glu60 i FTN-2 (HuHF Glu64) har karboksylaten 11,2 Å fra Fe og 7,8 Å nærmere kapselsenteret enn Fe (8CU8, cosinus +0,75). FTN-1 har Gly60. I FTN-2 sitter Glu60 mellom ferroksidasesenteret og hulrommet, samme side som His61 og Glu57. Behera og Theil (2014) og Bugg et al. (2026b) knytter slike karboksylater til overføring av Fe³⁺ mot hulrommet, men begge er bare lest som sammendrag. G60E er den eneste forskjellen i FC-skallet som endrer ladningen på hulromssiden, og er derfor en rimelig kandidat for H-RELEASE.

### 2.7 Hva dette betyr for forslagene

1. Kanalhypotesen bør utvides til en blokkhypotese (kanal og FC-skall). Blokkbytter (C-sporet) er derfor et naturlig utgangspunkt for forsøk.
2. MD av Asn106 bør sammenligne FTN-1- og FTN-2-omgivelsene og ikke bare villtype mot N106V (A-sporet).
3. Firefoldshypotesen har lavere forhåndssannsynlighet enn før (HuHF og FTN-2 deler ikke Leu/Val), men den er billig å teste.
4. G60E og R104K er rimelige enkeltvarianter å starte med, siden HuHF har FTN-2-resten på begge.
5. Det viktigste hullet i materialet er forsøk under like betingelser. Strukturoppslaget kan avgrense forslagene, men ikke avgjøre mellom dem.

### 2.8 Begrensninger

Alt er statisk og bygger på deponerte modeller (én for FTN-1). Tilordningen mot HuHF er bare brukt der den er pålitelig. Konsensusen er ikke en evolusjonær analyse, og PDB er skjevt utvalgt. Jeg har ikke undersøkt elektrontettheten. Avstandene til Asn106 kan derfor skyldes modelleringsvalg og bør kontrolleres før de tolkes funksjonelt.

## 3 Slik er forslagene vurdert

Hvert forslag har fått poeng fra 1 til 7 på fire sider ved gjennomførbarheten og ett poeng for verdi. Høyere er alltid bedre, det vil si lettere eller mer verdifullt. Poengene er skjønn og ikke målinger. Regn med ±1 på hver delskår, og bruk rangeringen som en pekepinn for rekkefølgen og ikke som en fasit.

### 3.1 Skalaer

Ankerpunktene for de fire gjennomførbarhetsskalaene og for verdi står i Tabell 4.

**Tabell 4.** Poengskalaene. Poeng mellom de angitte ankerpunktene gis etter skjønn.

| Skår | Hva den måler | 7 | 4 | 1 |
|---|---|---|---|---|
| **D** Data og materiale | Om det som trengs finnes | Finnes i repoet eller åpne databaser og kan lastes ned nå | Må hentes eller bygges, men er tilgjengelig | Krever materiale som ikke finnes, for eksempel nye proteinprøver eller upubliserte data |
| **M** Metode og kompetanse | Om metoden er etablert | Standardverktøy som prosjektet allerede bruker | Spesialisert metode med kjent protokoll, for eksempel konstant-pH-MD, PMF eller QM/MM | Metodeutvikling er nødvendig |
| **R** Ressurser og tid | Hvor mye maskintid, laboratorietid og arbeid det koster | Timer til dager på en vanlig datamaskin | Uker på én GPU-maskin, eller noen uker laboratorietid hos en samarbeidspartner | Måneder på klynge eller dyrt instrument |
| **T** Tolkbarhet og risiko | Om utfallet blir lesbart | Entydig tolkning, og feil oppdages lett | Tolkningen avhenger av modellvalg (kraftfelt, protonering), og kontroller trengs | Utfallet blir trolig tvetydig uansett |
| **G** Gjennomførbarhet | Gjennomsnitt av D, M, R og T, avrundet til heltall | Kan starte nå | Krever planlegging eller en samarbeidspartner | Uklart om det lar seg gjøre |
| **V** Verdi | Hvor mye utfallet endrer det vi tror | Kan skille hovedhypotesene for ti ganger-forskjellen eller avklare Asn106-rollen | Styrker eller svekker én hypotese, eller er en forutsetning for andre forslag | Hygiene: nyttig, men endrer ikke hva vi tror |
| **P** Prioritet | G × V (1–49) | | | |

Tabellene i kapittel 4 oppgir G avrundet og den uavrundede verdien i parentes, slik at avrundingen er synlig. Rangeringen etter P er en første sortering. Den anbefalte startrekkefølgen i kapittel 5 tar i tillegg hensyn til avhengigheter, for eksempel at en kontroll må gjøres før en beregning bygger på den.

### 3.2 Forutsetninger og følsomhet

Poengene gjelder for denne grunnantagelsen:

- Én arbeidsstasjon med 1–4 moderne GPU-er, eller tilsvarende skytid, i noen uker.
- Ingen egen våtlab. Forsøk forutsetter at proteinuttrykk, anaerob håndtering og stoppstrømning gjøres hos en samarbeidspartner.
- Prosjektets arbeidsmappe (rørledning, rådata og filer, rapp. vedlegg A.4) finnes ikke i repoet, men antas å være tilgjengelig for brukeren. Forslag som er merket «krever arbeidsmappen», får R og D vurdert ut fra det.
- Åpne databaser (PDB, UniProt, AlphaFold DB) er tilgjengelige.

**Tabell 5.** Hvordan poengene endres hvis forutsetningene endres.

| Endring | Effekt |
|---|---|
| Ingen GPU-tilgang | Alle MD-forslag får R − 2, ofte G − 1, og flyttes ett trinn ned i fase |
| Stoppstrømning og anaerob benk er tilgjengelig internt | Eksperimentforslag får D + 1–2 og R + 1–2 |
| Renset FTN-1 og FTN-2 finnes allerede | Eksperimentforslag får D + 2 |
| Tilgang til klynge med mange GPU-er | PMF, konstant-pH og full 24-mer-MD får R + 1–2 |
| Arbeidsmappen er ikke tilgjengelig | Forslag som bygger på den får D − 2 |

### 3.3 Faser

- **Fase 0 (dag 0–14).** Analyse av data som allerede finnes, kontroller og planlegging. Ingen GPU og ingen lab.
- **Fase 1 (uke 2–8).** Små beregninger og første forsøk via samarbeid. Resultatene avgjør om fase 2 er verdt å starte.
- **Fase 2 (måneder).** Større og sekvensielle prosjekter med portkriterier. Hver port har et kriterium for å stoppe eller gå videre.
- **Fase 3.** Høy risiko eller åpen metode. Tas med for å få ideene på listen, ikke for å bli startet først.

### 3.4 Evidensmerker

Utsagn fra rapporten beholder rapportens merker (tabell 1 i rapporten). Utsagn fra dette notatet har egne merker (Tabell 6).

**Tabell 6.** Evidensmerker i dette notatet.

| Merke | Betydning |
|---|---|
| **[Rapport]** | Siteres fra rapporten uten egen kontroll. Rapportens egne merker (Forsøk, Beregning, Litteraturberegning, Hypotese, Uavklart) står der de er gjengitt |
| **[Strukturoppslag]** | Lest direkte av deponerte koordinater eller sekvenser i denne sesjonen (kapittel 2) |
| **[Avledet]** | Regnet ut fra rapporterte eller avleste tall |
| **[Verifisert: kilde]** | Kontrollert mot den oppgitte kilden i denne sesjonen |
| **[Verifisert: sammendrag]** | Kontrollert mot sammendraget eller et søkeresultat for kilden i denne sesjonen. Fulltekst er ikke åpnet, så detaljer (tall, metoder, tilleggsmateriale) er ikke kontrollert |
| **[Ikke verifisert]** | Fra hukommelsen eller fra en delanalyse, ikke kontrollert mot kilden |
| **[Forslag]** | Ideen er ny og ikke testet |
| **[Hypotese]** | Forklaring som ikke er testet |

## 4 Oversikt over forslagene

Det er 53 forslag i sju spor. Hvert forslag har en egen beskrivelse i kapittel 6 med spørsmål, metode, hva som avgjør, avhengigheter, risiko og poeng. Tabell 7 under samler poengene (skalaene står i §3.1) og er sortert etter P, deretter etter uavrundet G, V og ID. P er avrundet G × V, så to forslag med samme P kan ha ulik uavrundet G.

**Spor:** A Asn106 (statisk re-sjekk, QM og MD) · B kanaler, dynamikk og protonering · C forsøk · D sekvens, evolusjon og strukturdata · E Mucorales · F metode og reproduserbarhet · G divergente og langsiktige ideer. Antall forslag per spor: A 9, B 17, C 13, D 3, E 4, F 4, G 3. Forslag som er slått sammen etter at delanalysene kom inn, står i kapittel 6 med merknad (A3 med D2, D4 med A2, B13 med A1, A11 med C3 og A12 med C9).

**Fase:** 0 = dag 0–14 uten GPU og lab, 1 = uke 2–8, 2 = måneder med porter, 3 = høy risiko (§3.3). Fase oppgitt som «0–1» betyr at deler kan gjøres tidlig.

**Tabell 7.** Alle forslag med poeng. D = data, M = metode, R = ressurser, T = tolkbarhet (1–7, høyere er lettere), G = gjennomsnitt (avrundet, uavrundet i parentes), V = verdi (1–7), P = avrundet G × V (1–49).

| Nr. | ID | Forslag | Fase | D | M | R | T | G | V | P | Avhenger av |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | D1 | Lås og kvalitetssikre forskjellskartet (36 forskjeller) | 0 | 7 | 7 | 7 | 6 | 7 (6,75) | 4 | **28** | – |
| 2 | C2 | Variantpanel i blokker (stoppstrøm) | 2 | 3 | 5 | 2 | 6 | 4 (4,0) | 7 | **28** | C0, B5 |
| 3 | C3 | Asn106-serie, andreskall-bytter og utgangsrute-kontroller (inkl. A11) | 1–2 | 3 | 5 | 3 | 5 | 4 (4,0) | 7 | **28** | C0, A5, A10 |
| 4 | C1 | Lastserie 12–192 Fe²⁺ per skall | 1 | 4 | 6 | 4 | 5 | 5 (4,75) | 5 | **25** | C0 |
| 5 | B5 | Variantblokker, låst prediksjonsliste og retrospektiv kalibrering | 0–1 | 5 | 5 | 4 | 4 | 5 (4,5) | 5 | **25** | D1 |
| 6 | D2 | Taksonomisk oppløst konservering og samvariasjon for posisjon 106 og FC-skallet (inkl. A3) | 0–1 | 5 | 7 | 7 | 5 | 6 (6,0) | 4 | **24** | D1 |
| 7 | A2 | Statisk re-sjekk: amidorientering med H, H-bondgraf, vann og hulrom bak Fe | 0 | 6 | 6 | 7 | 4 | 6 (5,75) | 4 | **24** | – |
| 8 | B1 | Fe²⁺-PMF gjennom trefoldskanalen, ett ion (FTN-1, FTN-2, HuHF) | 2 | 6 | 4 | 4 | 3 | 4 (4,25) | 6 | **24** | B2a, B3, B6a |
| 9 | B11 | To-ion-mekanismen (avansert prøvetaking) | 2 | 5 | 3 | 3 | 3 | 4 (3,5) | 6 | **24** | B1 |
| 10 | C4 | Heteropolymer-titrering (hybridskall) | 2 | 3 | 3 | 3 | 5 | 4 (3,5) | 6 | **24** | C0 |
| 11 | F3 | Felles forhåndsregistrert «forutsi-så-test»-logg | 0 | 7 | 7 | 7 | 6 | 7 (6,75) | 3 | **21** | – |
| 12 | F1 | Flytt arbeidsmappen til et versjonert repo og rett opp avvik | 0 | 5 | 7 | 7 | 7 | 7 (6,5) | 3 | **21** | – |
| 13 | B2a | Koblet protonering: PB/MC, PROPKA-dekomponering, ladning-av-skann | 0 | 6 | 5 | 6 | 4 | 5 (5,25) | 4 | **20** | – |
| 14 | B3 | Likevekts-MD av kanalene: radiusfordelinger, hydratisering, ensemble-PB | 1 | 6 | 6 | 4 | 5 | 5 (5,25) | 4 | **20** | B2a |
| 15 | A1 | Tetthet og re-raffinering av Asn106/Fe-regionen og ringsidekjedene (inkl. B13) | 0 | 6 | 5 | 6 | 3 | 5 (5,0) | 4 | **20** | – |
| 16 | B8 | Re-analyse av D131N-strukturene 9I1C, 9I1E og 9I1D | 0 | 3 | 6 | 7 | 4 | 5 (5,0) | 4 | **20** | – |
| 17 | C0 | Baseline-QC: er ti ganger reproduserbart? (port) | 1 | 4 | 6 | 4 | 6 | 5 (5,0) | 4 | **20** | – |
| 18 | A4 | QM-klynge (DFT) av Fe-setet med Asn106 i to orienteringer | 1 | 6 | 4 | 5 | 4 | 5 (4,75) | 4 | **20** | A1, A2 |
| 19 | B6a | DFT-klynger og kraftfelt-benchmark for Fe²⁺ | 1 | 6 | 4 | 5 | 4 | 5 (4,75) | 4 | **20** | – |
| 20 | D3 | Nematodefylogeni, forfedrerekonstruksjon og seleksjonstest | 1 | 4 | 5 | 6 | 4 | 5 (4,75) | 4 | **20** | D1 |
| 21 | B12 | Fe²⁺ i firefoldskanalen (negativ kontroll) | 2 | 6 | 4 | 4 | 4 | 5 (4,5) | 4 | **20** | B1 |
| 22 | A5 | FC-dimer-MD (minimal): apo, mono-Fe(II), di-Fe(II) | 1 | 4 | 4 | 5 | 4 | 4 (4,25) | 5 | **20** | A1, A2, A4 |
| 23 | A6 | Trimer- og delbur-MD med eksplisitt vann og ioner | 2 | 4 | 4 | 3 | 4 | 4 (3,75) | 5 | **20** | A5, porter Metall og Stabilitet |
| 24 | C6 | Protonfrigjøring og D₂O-isotopeffekt | 2 | 4 | 4 | 3 | 4 | 4 (3,75) | 5 | **20** | C2 |
| 25 | C7 | Fe²⁺-binding og -oksidasjon i FC (anaerob ITC) | 1–2 | 4 | 3 | 4 | 4 | 4 (3,75) | 5 | **20** | C0 |
| 26 | A10 | FEP/TI av N106X og andreskall-bytter | 2 | 4 | 3 | 4 | 3 | 4 (3,5) | 5 | **20** | A4, A5 |
| 27 | F2 | Lås motivdefinisjonene og kjør ny uavhengig test | 0–1 | 6 | 6 | 6 | 5 | 6 (5,75) | 3 | **18** | D1 |
| 28 | B9 | Støygulv for flaskehalsradius i stor skala | 0 | 5 | 6 | 6 | 5 | 6 (5,5) | 3 | **18** | – |
| 29 | A8 | Forbedret sampling: PMF for Fe²⁺-innløp og Fe(III)-utgang | 2–3 | 3 | 3 | 2 | 3 | 3 (2,75) | 6 | **18** | A2, A5, A6 |
| 30 | C10 | HDX-MS av FTN-1 og FTN-2 | 2 | 4 | 4 | 3 | 4 | 4 (3,75) | 4 | **16** | C0 |
| 31 | B4a | Firefold: vannbesetning, dewetting og Glu166-ring (MD) | 1 | 6 | 5 | 5 | 5 | 5 (5,25) | 3 | **15** | B2a |
| 32 | G1 | Fysiologisk regimemodell for hastighetsbegrensende trinn | 0–1 | 5 | 6 | 7 | 3 | 5 (5,25) | 3 | **15** | – |
| 33 | B15 | Enkel 1D-mekanistisk modell med PMF→rate-bro | 0–1 | 5 | 5 | 7 | 3 | 5 (5,0) | 3 | **15** | B2a, B6a |
| 34 | E2 | Kartlegg M1 og M2 mot kladene I og II | 0–1 | 2 | 6 | 6 | 5 | 5 (4,75) | 3 | **15** | – |
| 35 | E3 | Bygg og relaksér M1- og M2-24-merer og beregn kanalene | 1 | 5 | 5 | 5 | 4 | 5 (4,75) | 3 | **15** | F1, B3 |
| 36 | C9 | Struktur med Fe-belastning, eventuelt tidsoppløst (inkl. A12) | 3 | 2 | 3 | 2 | 5 | 3 (3,0) | 5 | **15** | – |
| 37 | A9 | QM/MM eller ML/MM for FC | 3 | 3 | 2 | 2 | 3 | 3 (2,5) | 5 | **15** | A4, A5 |
| 38 | E1 | Avklar paret i M1 (Asp/Asp eller Asp/Glu) | 0 | 4 | 7 | 7 | 7 | 6 (6,25) | 2 | **12** | – |
| 39 | B7 | Blandede FTN-1:FTN-2-kanaler (heteropolymerer, beregning) | 3 | 5 | 5 | 4 | 3 | 4 (4,25) | 3 | **12** | B3 |
| 40 | F4 | Kinetikkdatabase for kalibrering | 1 | 4 | 6 | 4 | 3 | 4 (4,25) | 3 | **12** | C-litteratur |
| 41 | C11 | Revers retning: Fe-frigjøring | 2 | 3 | 5 | 4 | 3 | 4 (3,75) | 3 | **12** | C0 |
| 42 | C8 | Kanalbindende metaller som sonder (Zn²⁺, Tb³⁺) | 1 | 4 | 5 | 3 | 3 | 4 (3,75) | 3 | **12** | C0 |
| 43 | A7 | Hel 24-mer i eksplisitt vann | 2 | 4 | 4 | 3 | 3 | 4 (3,5) | 3 | **12** | A5, A6 |
| 44 | E4 | Uttrykk og karakterisering av M1, M2 og M1:M2 | 2 | 2 | 4 | 3 | 5 | 4 (3,5) | 3 | **12** | – |
| 45 | B2b | Konstant-pH-MD i eksplisitt vann | 3 | 4 | 3 | 3 | 3 | 3 (3,25) | 4 | **12** | B2a |
| 46 | B6b | Maskinlærte potensialer for Fe²⁺ | 3 | 3 | 2 | 2 | 3 | 3 (2,5) | 4 | **12** | B6a |
| 47 | G3 | Knock-in av utvalgte varianter i C. elegans | 3 | 2 | 3 | 2 | 3 | 3 (2,5) | 4 | **12** | C2, C3 |
| 48 | C5 | Direkte innpassasjemål for Fe²⁺ | 3 | 2 | 2 | 2 | 3 | 2 (2,25) | 6 | **12** | C0 |
| 49 | B10 | Elastisk nettverk («poreånding») | 0 | 6 | 6 | 7 | 2 | 5 (5,25) | 2 | **10** | – |
| 50 | B14 | Mucorales M1/M2-heteromerer (triage) | 3 | 5 | 5 | 6 | 3 | 5 (4,75) | 2 | **10** | – |
| 51 | G2 | Stabilitetsforfiltrering av variantpanelet | 1 | 5 | 5 | 5 | 3 | 5 (4,5) | 2 | **10** | D1, B5 |
| 52 | B4b | Firefold: protonoverføring (reaktiv MD eller QM/MM) | 3 | 3 | 2 | 2 | 3 | 3 (2,5) | 2 | **6** | B4a |
| 53 | C12 | Chaperone-levering (PCBP-lignende) | 3 | 2 | 2 | 3 | 2 | 2 (2,25) | 3 | **6** | – |

**Hva tabellen viser.**

- **Høyest P (28) har D1, C2 og C3.** D1 er et rimelig og nesten risikofritt arbeid med kjente data (G 7, V 4). C2 (blokkpanelet) og C3 (Asn106-serien) har høyest verdi (V 7), men krever laboratorium, så de er ikke de første å starte (fase 1–2). Rangeringen etter P er derfor ikke det samme som startrekkefølgen (kapittel 5).
- **De ti forslagene med P ≥ 24** er fire forsøk (C1–C4), fire rimelige analyser (D1, D2, A2 og B5) og to PMF-forslag (B1 og B11) som er kostbare, men har høy verdi.
- **MD av Asn106 (spor A)** ligger rundt P 20 (A5, A6, A10) til 18 (A8). Den eneste MD-varianten som direkte tar «retning», er A8 (PMF for innløp og utgang), og den har lavest gjennomførbarhet (G 3). Forsøket som skiller rollene (C3) har høyere P enn noen MD-variant, og A2 og A1 er forutsetningene for at MD starter i riktig orientering.
- **C0 er en port og ikke en prioritet etter P.** Poenget (20) undervurderer rollen: uten at gapet er reprodusert, er C1–C11 ikke tolkbare.
- **Spor E og G har lavest P** (gjennomsnitt 13,5 og 12,3). De er med for å få ideene på listen.

## 5 Anbefalt startrekkefølge, porter og stoppkriterier

Rangeringen etter P i kapittel 4 er en første sortering. Startrekkefølgen under tar i tillegg hensyn til avhengigheter, til at noen forslag er porter for andre, og til at enkelte billige forslag bør gjøres først selv om de ikke har høyest P. Tidsanslagene er grove og ikke målt.

### 5.1 Prinsipper

1. **Start med det som er billig og kan avgjøre noe.** Fase 0 bruker bare data som allerede finnes og en vanlig datamaskin.
2. **Ingen dyre beregninger før en port er bestått.** Kraftfeltet må treffe kjente metallsteder, og strukturutgangspunktet må være avklart, før PMF-er og Fe-lastet MD tolkes.
3. **Forsøk veier tyngre enn MD ved konflikt.** MD genererer hypoteser og velger varianter.
4. **Lås prediksjonene før data kommer.** Delanalysene har skrevet prediksjoner med sannsynligheter (PA0–PA16 i spor A, P1–P6 i spor B). De føres inn i prediksjonsloggen (F3) med denne committen som tidsstempel.
5. **MD kan ikke alene avgjøre «retning».** Spontan Fe²⁺-passasje er sjelden på ns–µs, og Fe³⁺-frigjøring tar sekunder. Retningen nærmes med PMF for innløp og utgang (A8), med kontaktstatistikk langs rutene (A6) og med forsøk som skiller rollene (C3).

### 5.2 Fase 0: dag 0–14, uten GPU og uten lab

Tabell 8 følger avhengighetene mellom trinnene og ikke bare P.

**Tabell 8.** Fase 0 i anbefalt rekkefølge.

| Nr. | Forslag | Hva gjøres | Hvorfor først | Tid |
|---|---|---|---|---|
| 1 | F3, B5 | Lås variantblokker, terskler og prediksjoner med dato og SHA-256 før noe regnes | Rimelig, og beskytter mot etterrasjonalisering | 1 dag |
| 2 | C0 (skrivebordsdel) | Hent Mubarak-SI og rådata. Les N106V-kurvene: fortegn og størrelse på avviket, og hva «ti ganger» er definert som (hastighet, amplitude eller tid til halvparten) | Fortegnet og størrelsen står ikke i rapporten, og flere forslag avhenger av dem | 1–2 dager |
| 3 | D1 | Lås og kvalitetssikre forskjellskartet (36 forskjeller). Kontrollér tilordningen mot HuHF der den er usikker | Grunnlag for C2, B5 og D2. Nær null kostnad | 0,5 dag |
| 4 | A2 | Amidorientering med H-atomer, H-bondgraf, vann og hulrom bak Fe, CAVER | Billig, og avgjør om gropen og vannet er robuste | 1–3 dager |
| 5 | A1 | Re-raffiner 7URH og 7USN (og ringsidekjedene) fra strukturfaktorene | Nødvendig for å starte MD i riktig orientering | 1–4 dager (krever raffineringsprogram på brukerens maskin) |
| 6 | D2 | Taksonomisk oppløst konservering for posisjon 106 og gropen | Sier om Asn106 er en nematodespesialitet | 1–2 dager |
| 7 | B2a | Les `.propka`-filene først (minutter), deretter PB/MC-titrering og ladning-av-skann | Leverer protoneringsscenarier til alle MD-forslag. Tester Glu131-hypotesen for 230 mV | 1–3 dager |
| 8 | B8, B9 | Re-analyser D131N-strukturene (hvis koordinatene kan hentes). Mål støygulvet for flaskehalsradius over ca. 300 oppføringer | B8 gir strukturell støtte for ringen. B9 sier om 0,61 mot 0,90 Å er støy | 1–2 dager hver |
| 9 | F1, F2 | Flytt arbeidsmappen til et versjonert repo, rett opp avvikene (CAVER 725/726, F3 i 1EUM) og lås motivdefinisjonene | Hygiene. Gjør at senere sammenligning er mulig | 1–3 dager |
| 10 | A4 (xtb), MD-inndata | Fe(II)-klynger med xtb som forhåndsscreening. Bygg L1-dimerer for 7URH, 7USN, 3AJO og 8CU8 med to Asn106-orienteringer. Fe²⁺ i vannboks (216 vann) for port 3 | Gjør fase 1 klar til å starte | 3–7 dager |
| 11 | Lab | Avklar samarbeidslab, stoppstrøm, ITC og SEC-MALS. Bestill gener for C2 og C3. Start kloning av N106-serien | Kloning har lang ledetid | 1–2 dager (ledetid uker) |
| 12 | E1, E2, G1, B15 | Billige sidespor som kan gjøres parallelt: M1-paret, kartlegging av M1/M2 mot kladene, regimemodell og 1D-modell | Lav verdi, men også lav kostnad | etter behov |

### 5.3 Fase 1: uke 2–8

- **Beregning (1 GPU).** A5 i minimal utgave (seks systemer × tre replikater × 100–200 ns) etter port 2 og 3. B3 og B4a (kanal-MD uten Fe²⁺) etter port 4. B6a (DFT-benchmark for Fe²⁺). A4 (DFT) etter xtb-screening. D3 (nematodefylogeni) og E3 (M1/M2-modeller) som sidespor.
- **Forsøk via samarbeid.** C0 først, deretter C1 (lastserie). C3 starter med N106V gjentatt under identiske betingelser og tre varianter (N106A, N106D, N106Q) og de to utgangsrute-kontrollene (E57A, E136A). C7 for villtype. C8 hvis FC-døde kontroller finnes.
- **Parallelt:** B5 ferdig kalibrert mot D131N i HuHF, og F4 (kinetikkdatabase) hvis rådata er hentet.

### 5.4 Fase 2: måneder, med porter

- **Beregning.** B1 (PMF for ett Fe²⁺ gjennom trefoldskanalen) etter port 3, 4 og 6. B11 (to-ion-mekanismen) og B12 (firefold) etter at B1 er konvergert. A6, A8 (bare Fe²⁺) og A10 etter port 5 og 8.
- **Forsøk.** C2 (variantpanelet i blokker) etter at C0 har reprodusert gapet. C4 (hybridskall), C6 (protoner og D₂O), C10 (HDX-MS) og C11 (Fe-frigjøring) etter at C2 har lokalisert effekten.

### 5.5 Fase 3: høy risiko

A8 for Fe(III)-utgang, A9 (QM/MM), C5 (direkte innpassasjemål), C9 (struktur med Fe), C12 (chaperon), B2b, B4b, B6b, B7, B14, G3 (knock-in) og E4. Disse er med for å få ideene på listen og er ikke ment å startes først.

### 5.6 Porter og stoppkriterier

Porter har en betingelse for å gå videre og en handling hvis den ikke er oppfylt. Terskelverdiene er **[Forslag]**, og MD-størrelsene er grove. Tabell 9 viser de åtte portene.

**Tabell 9.** Porter. Nummereringen er felles for alle spor. Delanalysenes egne betegnelser (K1–K6 i spor A, G0–G3 i spor B) står i siste kolonne.

| Port | Gjelder | Bestått hvis | Hvis ikke | Delanalyse |
|---|---|---|---|---|
| 1 «Artefakt» | C0, før C1–C11 | Gapet er minst 4× i minst to batcher med lik samling og aktiv fraksjon | Gap under 3× eller batchavhengig: H-ARTEFACT støttes. Normaliser per aktivt FC, og utsett C2–C11 | C |
| 2 «Struktur» | A1, A2, A4 (xtb), dag 0–14 | Et terminalt amid-atom ligger høyst 2,6 Å fra Fe etter re-raffinering uten Fe–Asn-restraint (skift under 0,4 Å) i minst 5 av 6 kjeder, og xtb- eller DFT-klyngen gir stabil Fe–O/N 2,1–2,6 Å i minst én orientering | Kontakten forsvinner, eller begge orienteringer dissosierer: dropp «Asn106 som ligand», omformuler N3 til andreskall eller vannformidlet, og kjør MD uten Fe–Asn-antakelse. **Uavgjort er ikke stopp** (mest sannsynlig utfall): kjør begge orienteringer som egne startsett | A: K1 |
| 3 «Metall» | før A5 og B1 | (a) Fe²⁺ i vann: koordinasjonstall 6 og Fe–O 2,1 ± 0,1 Å. (b) Mg²⁺ 1D-PMF i HuHF-subsystem: minima innen ±1,0 Å fra deponerte steder (3AJO z 48,5 og 54,6; 7A6A Na⁺ z 50,1). (c) FC-dimer i begge metallmodeller (12-6-4 og bundet): Fe beholder Glu23-, Glu58- og His61-kontakt i minst 2 av 3 replikater × 100 ns, Cα-RMSD-platå under 2 Å og Fe under 1 Å fra krystallposisjonen | Ett reparasjonsforsøk (parametre og restraints, ikke tuning mot ønsket Asn-kontakt). Ellers bare bundet modell, og Fe···Asn-resultater merkes «modellavhengige». Feiler begge: ingen Fe-lastede konklusjoner, kjør apo og grop-hydratisering, og gå til A4 og A9 | A: K2. B: G0 og G2 |
| 4 «Stabilitet» | B3, B4a, B1 | Cα-RMSD-platå under 2 Å, flaskehals-median innen 0,3 Å av krystallverdien og ringene beholder naboavstand ±1 Å | Revurder protonering og oppbygging. Ingen PMF på ustabile systemer | B: G1 |
| 5 «Effekt» | etter A5 (uke 3–6) | Minst én av O1–O5 skiller villtype og N106V med over 2σ og minst 20 % i begge metallmodeller, og første og andre halvdel av banene stemmer innen 1σ | Ikke eskalér A6–A8 for Asn106 (N3 og N4 mister MD-støtte). Behold G60E/E60G (A6) og Fe²⁺-minimal A8, og flytt ressurser til C3 og A4/A9. A7 starter ikke uten denne porten | A: K3 |
| 6 «Barriererealisme» | B1 (lett utgave), A10 | HuHF-barrieren er høyst ca. 10 kcal/mol, rangeringen holder i en andre protoneringstilstand, og N106V gir ΔΔG_bind(Fe²⁺) under 3 kcal/mol uten kollaps av Fe-bindingen (tidligfasen følger villtype) | Kraftfelt eller metallmodell mistenkes. Fe–Asn-energier brukes ikke kvantitativt, og modellen kalibreres mot A4. Ingen konklusjon om kanalens bidrag: flytt ressurser til B6a og FC-regionen. Forlat B1 og B11 hvis replikater avviker over 2 kcal/mol, HuHF-barrieren er over 12 kcal/mol uten forklaring, eller rangeringen snur mellom kraftfelt | A: K4. B: G3 |
| 7 «H1-test» | etter A8 (Fe(III)-utgang, uke 8+) | Gyldig bare hvis E57A og E136A gir minst 2 kcal/mol høyere barriere (ellers ser ikke oppsettet rutefølging) | **N1 falsifiseres i MD** hvis ΔΔG‡ for N106V (absoluttverdi) er under 1 kcal/mol og Asn106 (tungatom) er innen 5 Å fra Fe-komplekset i under 10 % av ruteposisjonene lenger enn 4 Å fra sted A. N1 gjenåpnes hvis ΔΔG‡ er minst 2 kcal/mol med Asn106-kontakt: gå til rad 15 og 17 i Tabell 12 (C3) | A: K5 |
| 8 «Budsjett» | før fase 2 og før hver ny PMF | Målt ns/dag på én GPU for L1 og L3 gir høyst 4 GPU-uker per PMF og høyst 8 per hypotese. Prediksjonene er låst, og minst ett sett fra C3 er i gang | Over budsjett: Fe²⁺-minimal utgave (1D, villtype og N106V, L2), eller utsett. Ingen fase 2 uten port 3 og 5 | A: K6 |

**Samlet avbruddskriterium for Asn106-MD:** port 2 uten kontakt, og port 5 uten effekt, med flat N106X-serie i C3. Da stoppes Asn106-MD, mens C3, G60E/E60G og C9 kan fortsette. Andre avbruddsregler: B4b avbrytes hvis sannsynligheten for sammenhengende vannsøyle er under 5 %. B6b avbrytes hvis kontrolltesten mot DFT feiler. B2b prioriteres ikke hvis B2a viser at ringenes pKₐ ligger langt fra pH 6–7. B7 og B14 venter på eksperimentell støtte for heteropolymerer (C4).

### 5.7 Hva et utfall betyr for neste valg

**Tabell 10.** Utfall i de tidlige forsøkene og neste steg. Utfallene er ikke uttømmende.

| Utfall | Tolkning | Neste steg |
|---|---|---|
| C0: gapet er under 3× eller varierer mellom batcher | H-ARTEFACT | Normaliser per aktivt FC, revurder, og utsett C2–C11 |
| C0: gapet er minst 4× i minst to batcher | Ti ganger er reelt | C1 og C2 |
| C1: k₂/k₁ er konstant ved og under 48 Fe/skall | Tidlig trinn (ENTRY eller FC) | C4 og C7 skiller dem |
| C1: gapet vokser med lasten, eller andre runde kollapser i ett protein | H-RELEASE | C3, C11 og A8 (Fe(III)-utgang) |
| C2: gevinst fra blokk A0, A1 eller X | H-ENTRY | B1 og B11, og C4 og C8 |
| C2: gevinst fra C | FC eller H-RELEASE | C3, C7, A5 og A10 |
| C2: gevinst fra F | H-FOURFOLD | C6 og B4a/B12 |
| C2: ingen enkeltblokk, men PROX redder minst 0,7 | Fordelt og additivt | Kombinasjonsvarianter og B5-kalibrering |
| C2: PROX redder under 0,3 | S-blokken (distale) eller H-ARTEFACT | C10 og C0 på nytt |
| C3: DFP, Fe-affinitet eller isotopeffekt endres | Asn106 tuner FC (N3) | A4, A9, A10 og C7 |
| C3: flat N106X-serie | Asn106 har ingen rolle for ti ganger | Stopp Asn106-MD og gå videre med C2 og B1 |

### 5.8 Minste meningsfulle sekvenser

**Bare beregning, høyst tre uker og én GPU.**
- **Dag 0–7 (CPU):** F3 og B5 (lås), D1, A2, A1, D2, B2a, B9. Fe²⁺ i vann for port 3. xtb-screening (A4). Bygg MD-inndata.
- **Dag 7–14:** port 2. A5 (første kjøringer) og B3 for 7USN, 7URH og 3AJO (ett helt skall × 100 ns og tre subsystem-replikater × 200 ns), parallelt med B4a (firefold-subsystem, 2 × 200 ns).
- **Dag 14–21:** port 3 (Mg²⁺ 1D-PMF i HuHF) og port 4. Deretter første grove B1 (30 vinduer × 10–15 ns, ett replikat) og port 6. Port 5 rundt uke 5.
- **Hva dette forteller:** om den statiske forskjellen overlever dynamikk (B3), om firefoldsporen er våt (B4a), om kraftfeltet treffer kjente metallsteder (port 3), en første grov barriererangering (B1), og om Asn106 har en rolle i MD (A5). Alt er hypotesegenerering, ikke avgjørelse.

**Med samarbeidslab, første åtte uker.**
- **Uke 0–2:** avklar kapasitet, bestill gener, hent Mubarak-SI. Start C0 (tre batcher).
- **Uke 2–6:** C0 ferdig og port 1. C1 (lastserie). C3 med N106V og tre varianter, og E57A og E136A som kontroller.
- **Uke 6–8:** C2 bestilt, C7 for villtype, og beslutning om fase 2 etter Tabell 10.

## 6 Forslagene per spor

Hvert forslag har samme oppsett: **Spørsmål**, **Metode**, **Hva avgjør**, **Avhengigheter og risiko** og en linje med poeng på formen «D · M · R · T → G (uavrundet) · V · **P** · Fase · tidsbruk». Skalaene står i §3.1, og evidensmerkene i §3.4. Tall fra rapporten er merket med «rapp.» og avsnitt, og tall fra §2 er **[Strukturoppslag]**. Spor A (Asn106) kommer først fordi det var det mest konkrete ønsket. Sporene B og C følger, og D–G er mindre og billigere.

### Spor A – Asn106: retning og funksjonell rolle (statisk re-sjekk, QM og MD)

Sporet kommer fra delanalyse A, som jeg har lest og redigert. Kontaktavstandene mellom Asn106 og Fe og den radielle geometrien har jeg gjentatt selv (§2.5–2.6) og fått samme tall. Ruteanalysen, vanntråd- og flip-vurderingene, kostnadsanslagene og MD-designet er ikke gjentatt. Delanalysen er lagt ved i full lengde i `underlag/spor-a-asn106.md`.

**Hva «retning» betyr her.** Rapporten og Mubarak et al. (2023) spør om Asn106 hører til jernets vei fra kanal til ferroksidasesenter (Fe²⁺ inn) eller fra senteret til hulrommet (Fe³⁺ ut). Statisk ligger Asn106 på yttersiden av Fe (§2.5), og verken inngangsruten eller utgangsruten går forbi sidekjeden (4,3–6,8 Å unna de beste rutene i delanalysens grove analyse). Den som skal teste «retning», må derfor ha fire alternativer i hodet og ikke to: utgang, innløp, tuning av ferroksidasesenteret og tilgang fra yttersiden.

**Tabell 11. Roller Asn106 kan ha (N1–N7).** [Strukturoppslag og Hypotese]. «Rang» er delanalysens kvalitative vurdering og er svært usikker. N106V følger villtype ved 2 s og avviker etter 10 s (rapp. I.1, I.9).

| ID | Rolle | For | Mot | Hva diskriminerer | Rang |
|---|---|---|---|---|---|
| N1 | Utgangsrelé for Fe³⁺ (FC → hulrom), forfatternes forslag | N106V avviker sent | Asn106 på yttersiden av Fe; 4,3–6,8 Å fra beste rute; HuHF E61A (= FTN Glu57) svekker Fe³⁺-overføring [Verifisert: sammendrag, Bugg 2026b] | PMF-barriere WT mot N106V; ikke-additivitet med E57A/E136A | lav, testes for å falsifiseres |
| N2 | Innløp og posisjonering av Fe²⁺ mot FC | ND2 trans til His61 i 7URH | N106V uendret ved 2 s | Fe²⁺-affinitet og tidligfase | lav |
| N3 | Andre skall eller direkte ligand som stiller inn FC (geometri, Fe-affinitet, produktretensjon) | Fe···ND2 2,42–2,50 Å i 6 av 6 kjeder (7URH); Mg-bundet vann i 3AJO sitter 1,09 Å fra ND2-posisjonen (men ikke i 7A6A med Na⁺, §2.5); N106V er nesten isosterisk | FTN-1 har også Asn106, men kontakten er 3,8 Å; tidligfase uendret | Fe···Asn-kontakt og χ1 i MD; ΔΔG for Fe-binding (FEP); diferrisk peroksid-forløp (≈ 650 nm) | **høyest** |
| N4 | O₂-, vann- og protontilgang via gropen fra yttersiden til Asn106-lommen | grop 0,9–1,25 Å, 16–20 Å lang, i alle tre FTN-modeller og ikke i HuHF | N106V uendret ved 2 s, selv om O₂-reaksjonen er tidlig | sammenhengende vanntråd; D₂O-effekt; grop-varianter (F105A, I22/Y25) | moderat |
| N5 | Indirekte via kjernedannelse | N106V påvirker sen fase | Asn106 er 15–17 Å fra hulromsflaten | ingen egen observabel | ikke selvstendig |
| N6 | Dynamisk kobling til Lys104/Phe105/Glu108 (FTN-1 mot FTN-2) | FTN-1 bare g−, FTN-2 trans; 104 binder N-terminalen til nabounderenheten | Phe105 berører ikke Asn106-sidekjeden direkte | χ1-populasjon, ΔG(rotamer); andreskall-bytter | moderat, kan høyst forklare sene faser |
| N7 | Glu60 (FTN-1 Gly60) som fanger eller utgangsrest på hulromssiden | karboksylat 10,8 Å fra Fe; klynge med Glu57/Asp56/Glu64; FTN-2 = HuHF ≠ FTN-1 | kler ikke beste statiske rute | Fe–Glu60-kontakter; G60E/E60G | moderat |

Fe-setet er bare delvis besatt i modellene (okkupans 0,80/0,50/0,50 i 7URH/8CU8/7USN, §2.5), og bare ett Fe per underenhet er modellert. Diferrisk tilstand og karboksylatskift kan derfor endre bildet, og N1 og N2 kan ikke avskrives på statisk grunnlag.

#### Design av MD-kampanjen

Dette er en sammenfatning. Den fulle versjonen står i `underlag/spor-a-asn106.md`.

- **Modellstige.** L0: QM-klynge (100–150 atomer). L1: ferroksidasesenter-dimer, altså én underenhet pluss naboen som gir N-terminalen mot Lys104 (≈ 4–6 × 10⁴ atomer, ≈ 300–600 ns per GPU-døgn). L2: trefoldstrimer (≈ 7 × 10⁴). L3: delbur, trimer pluss 9–12 naboer med restraints i kanten (≈ 1,2–2 × 10⁵). L4: hel 24-mer (≈ 4 × 10⁵ atomer, ≈ 40–80 ns per døgn). Atomtall og hastigheter er grove anslag fra hukommelsen **[Ikke verifisert]**.
- **Metall.** Kjør alltid minst to metallmodeller: en ikke-bundet 12-6-4-modell (Li og Merz) og en bundet modell (MCPB.py-stil) for ligandene. Regn bare konklusjoner som robuste når de er like i begge. Om 12-6-4-parametre finnes for Fe²⁺ og Fe³⁺, må kontrolleres i tilleggstabellene **[Ikke verifisert]**. Fe³⁺ er sterkt hydrolysert ved pH 6,2 og må modelleres som diferrisk μ-oksid- eller μ-hydroksidkompleks med fast sammensetning, eller i QM/MM.
- **Protonering (pH 6,2).** His61 med NE2–H; Glu23, Glu58 og Glu103 som koordinerende karboksylater; karboksylatklyngen Asp56/Glu57/Glu60/Glu64 vurdert med PROPKA og APBS og simulert både deprotonert og med ett proton delt mellom Glu60 og Glu64 (OE···OE 3,32 Å).
- **Asn106-orientering.** Et plant amid snur ikke i vanlig MD. Start to separate sett (som modellert og snudd, eventuelt også med Gln19 snudd) og vekt dem etter A1 og A4.
- **Minste meningsfulle delmengde.** FTN-2 villtype apo; FTN-2 villtype med Fe (begge orienteringer); FTN-2 N106V med Fe; FTN-1 med Fe (7USN, g−-rotamer); HuHF med Fe i stedet for Mg (3AJO). Seks systemer × 3 replikater × 100–200 ns, omtrent 5–20 GPU-døgn (grovt). Full matrise med N106A/Q/D, andreskall-bytter (F105A/K104R/E108A og A105F/R104K/A108E) og G60E/E60G: ≈ 10 µs, 25–50 GPU-døgn.
- **Forhåndsregistrerte observabler.** O1: χ1/χ2 og andel tid med Fe···O eller Fe···N under 3,0 Å. O2: antall vann innen 3,2 Å av ND2-posisjonen (referanse: ett vann i 3AJO med Mg²⁺, ingen i 7A6A med Na⁺). O3: H-bondgraf og sammenhengende vanntråd fra bulk til Fe-bundet vann. O4: åpen grop (sondradius ≥ 1,2 Å) i prosent av frames, med CAVER 3.0.3 på øyeblikksbilder. O5: Fe-koordinasjon og karboksylatskift. O6: Glu60–Fe og Glu57/Glu136-kontakter (kalibrering mot litteraturen). O7: dynamisk kryss-korrelasjon og nettverksanalyse mellom Asn106 og 104/105/108. O8: frienergi for χ1 og amid-flip.
- **Beslutningsterskel.** En forskjell mellom villtype og variant teller bare hvis den er større enn to standardavvik mellom replikater og minst 20 % relativt (O2–O4) eller minst 1 kcal/mol (O8).
- **Hva klassisk MD ikke kan.** Spontan Fe²⁺-passasje er sjelden på ns–µs, Fe³⁺-frigjøring og mineralisering tar sekunder, protonoverføring (Grotthuss) og ladningsoverføring ligger utenfor kraftfeltene, og Fe²⁺/Fe³⁺-parametrene kan ha feil på flere kcal/mol **[Ikke verifisert]**. «Retning» kan derfor bare nærmes med kontaktstatistikk langs rutene, PMF for innløp og utgang (A8) og eksperimentelle diskriminatorer (C3).
- **Valideringskroker.** (i) N106V skal ikke gi stor tidligfase-effekt (ΔΔG for Fe-binding over 3 kcal/mol ville motsi at N106V følger villtype ved 2 s). (ii) Glu57- og Glu136-kontakt og rutefølging skal gjenskapes (Behera og Theil, rapp. I.1). (iii) Trefoldsflaskehalsen skal gjenskapes (0,90 mot 0,61 Å, rapp. I.9) før ioner legges til. (iv) Skriv forventede utfall for variantene før simulering og forsøk (F3).

#### Hva et resultat peker mot

Delanalysen har laget en matrise som kobler hver observerbar til rollene i Tabell 11. Den er et **[Forslag]** bygget på Tabell 11 og ikke på nye data. `+` betyr at rollen forutsier en målbar forskjell mellom villtype og variant, eller at observasjonen peker mot den. `(+)` betyr at det bare skjer via en indirekte vei. `0` betyr ingen forutsigelse. `–` og `(–)` betyr at observasjonen motsier rollen, sterkt og svakt. N5 er ikke selvstendig og er utelatt. Rad 1 og 2 er kjente: N106V følger villtype ved 2 s og avviker etter 10 s (rapp. I.1 og I.9). **Fortegn og størrelse på avviket står ikke i rapporten** og må leses av Mubarak et al. sine primærdata (første dag i fase 0).

**Tabell 12.** Observerbare og hva de peker mot. Parentesen viser forslag.

| # | Observerbar (forslag) | N1 utgang | N2 innløp | N3 FC-tuning | N4 grop og proton | N6 andreskall | N7 Glu60 |
|---|---|---|---|---|---|---|---|
| 1 | Kjent: N106V = villtype ved 2 s | 0 | – | (–) | (–) | 0 | 0 |
| 2 | Kjent: N106V avviker etter 10 s | + | 0 | + | (+) | (+) | 0 |
| 3 | Amid-atom ≤ 2,6 Å fra Fe overlever re-raffinering, O-donor foretrukket (A1, A2) | 0 | 0 | + | 0 | 0 | 0 |
| 4 | Vann i ND2-posisjonen ved Val, Ile eller Leu når sted A har metall (A2) | 0 | 0 | + | (+) | 0 | 0 |
| 5 | Gropen (sonde ≥ 0,9 Å) åpen i alle FTN-modeller og lukket i HuHF (A2) | 0 | 0 | 0 | + | (+) | 0 |
| 6 | Fe···Asn-kontakt og Fe-koordinasjon skiller villtype og N106V i MD (A5) | 0 | 0 | + | 0 | (+) | 0 |
| 7 | Vanntråd fra bulk via Asn106-lommen til Fe-vann er brutt i N106V (A5, A6) | 0 | 0 | (+) | + | (+) | 0 |
| 8 | ΔΔG_bind(Fe²⁺) for N106V ≥ 2 kcal/mol (A10); over 3 motsier rad 1 | 0 | (+) | + | 0 | 0 | 0 |
| 9 | Fe(III)-utgang: ΔΔG‡(N106V) ≥ 2 kcal/mol og Asn106 innen 5 Å fra komplekset (A8) | + | 0 | 0 | 0 | 0 | 0 |
| 10 | Fe²⁺-innløp: ΔΔG‡(N106V) ≥ 2 kcal/mol (A8) | 0 | + | 0 | 0 | 0 | 0 |
| 11 | G60E eller E60G flytter Glu60–Fe-kontakt og PMF-brønn på hulromssiden (A6, A8) | (+) | 0 | 0 | 0 | 0 | + |
| 12 | Fri energi for χ1 (trans mot g−) skifter ≥ 1 kcal/mol med andreskall-bytter (A10) | 0 | 0 | (+) | 0 | + | 0 |
| 13 | Peroksidamplitude og -forfall (≈ 650 nm) og Fe-affinitet endret i N106V (C3) | 0 | (+) | + | (+) | (+) | 0 |
| 14 | D₂O- eller pH-avhengig sen effekt, og grop-variant (F105A, I22V) etterligner N106V (C3) | 0 | 0 | 0 | + | (+) | 0 |
| 15 | N106V gir ingen ekstra effekt oppå E57A eller E136A, «samme steg» (C3) | + | 0 | (+) | 0 | 0 | 0 |
| 16 | N106X-rekke: D tydelig ulik villtype, V ≈ A ≈ L, Q nær villtype (C3) | 0 | 0 | + | (+) | 0 | 0 |
| 17 | N106V har under 50 % av effekten i FTN-1 (g−, Fe···N 3,8 Å) sammenlignet med FTN-2 (C3) | – | 0 | + | 0 | + | 0 |
| 18 | G60E (FTN-1) øker og E60G (FTN-2) senker A310-hastigheten (C3) | (+) | 0 | 0 | 0 | 0 | + |

**Lesemønstre.**
- **N3 (tuning av FC):** rad 3, 4, 6, 8, 13 og 17 samlet. Neste steg er A9 og Fe-bindingsmålinger (C7, Mössbauer).
- **N1 (utgang):** rad 9 og 15 uten rad 3, 4, 6 og 13. Asn106s avstand til ruten må da forklares, enten ved en dynamisk portrest eller ved en rute via lommen i trans-rotameren.
- **N4 (grop og proton):** rad 5, 7 og 14. Neste steg er ligandsampling (O₂ eller Xe), D₂O og grop-mutanter.
- **N6 (andreskall):** rad 12 og 17 pluss epistase mellom andreskall-bytter og N106V, uten endring i rad 3 og 4. Da er Asn106 rapportør for andreskallet.
- **N7 (Glu60):** rad 11 og 18 uten Asn106-effekt. Da bidrar Glu60 uavhengig til ti ganger-forskjellen.
- **Ingen rolle:** ingen rad over terskelen i MD (port 5) og flat N106X-serie. Da er effekten indirekte eller utenfor modellene, og Asn106-MD stoppes. Forsøk veier tyngre enn MD ved konflikt, siden MD genererer hypoteser og velger varianter.

**Subjektiv prior** for at rollen er hovedforklaringen på N106V-avviket: N3 0,30; N1 0,15; N4 0,15; N6 0,10; N7 0,05; N2 0,03; indirekte eller uforklart (N5, artefakt) 0,22 **[Forslag; subjektive sannsynligheter, ikke kalibrert]**. N1 er satt lavere enn forfatternes forslag gir inntrykk av fordi Asn106 ligger 4,3–6,8 Å fra de beste statiske rutene, men ikke lavere enn 0,15 fordi statikk ikke utelukker en dynamisk portrolle.

**Forhåndsregistrerte prediksjoner.** Delanalysen skrev 17 prediksjoner (PA0–PA16) med subjektive sannsynligheter før noen MD eller nye forsøk, daterte 18. des. 2026. De står i `underlag/spor-a-asn106.md` (avsnitt 7) og føres inn i prediksjonsloggen (F3) med denne committen som tidsstempel. Eksempler: et terminalt amid-atom ligger høyst 2,6 Å fra Fe etter re-raffinering uten Fe–Asn-restraint i minst 5 av 6 kjeder av 7URH (p = 0,75, PA1); tettheten skiller O fra N entydig (p = 0,15, PA2); N106V har under halvparten av effekten på A310 ved 10 s i FTN-1 sammenlignet med FTN-2 (p = 0,6, PA12); E57A og E136A gir minst to ganger større avvik enn N106V (p = 0,7, PA14); A0 pluss C5 i FTN-1 gir minst fem ganger raskere A310 ved 2 s (p = 0,3, PA16). Siden N106V ikke endrer tidligfasen, er prediksjonene om store tidlige effekter av andreskall-bytter satt lavt. Det betyr at Asn106 og 104/105/108 trolig forklarer en del av ti ganger og ikke hele **[Avledet]**.

#### A1. Tetthet og re-raffinering av Asn106/Fe-regionen (inkluderer ringrestene Asn127, Gln130 og Glu131 fra B13)

- **Spørsmål:** Er Fe···ND2 2,44 Å i 7URH en reell nærkontakt, hvilket atom (O eller N) ligger der, og er Asn106 (og Gln19) snudd? Er Fe-okkupansen (0,8/0,5) konsistent med differensetetthet? Har ringsidekjedene Asn127, Gln130 og Glu131 i 7USN og 8CU8 flere konformere enn modellert?
- **Metode:** Strukturfaktorer finnes på PDB-speilet for 7URH (257 733 refleksjoner) og 7USN (366 557), men bare som F_meas, σ og fri-flagg, uten kartkoeffisienter **[Strukturoppslag]**. Re-raffiner i fire varianter (som deponert; Asn106 snudd; Asn106 og Gln19 snudd; med og uten Fe–ligand-restraints og fri Fe-okkupans). Sammenlign R-free, mFo–DFc ved O/N-posisjonene og ved Fe, B-faktorer og H-bondmønster (Reduce/MolProbity med H). For 8CU8 trengs EMDB-kartet (utenfor speilet). Gjør tilsvarende for ringrestene.
- **Hva avgjør:** Snudd modell med lavere R-free eller ryddigere differansekart: Asn106 er O-donor (N3 styrkes, MD startes snudd). Ingen skille: begge orienteringer kjøres som separate MD-startsett. Fe flytter seg minst 0,4 Å eller kontakten forsvinner uten restraints: artefakt.
- **Risiko:** O (8 e) og N (7 e) er nær umulige å skille i tetthet, også ved 1,47 Å. Fe-okkupans korrelerer med B. Sannsynlig utfall er «ikke avgjort». Raffineringsprogram må ligge på brukerens maskin (ikke installert her).
- **Poeng:** D 6 · M 5 · R 6 · T 3 → G 5 (5,0) · V 4 · **P 20** · Fase 0 · 0,5–2 dager.

#### A2. Statisk re-sjekk: amidorientering med H-atomer, H-bondgraf, vann og hulrom bak Fe (inkluderer vann- og hulromskartet)

- **Spørsmål:** Hvilken orientering gir best H-bondnett når H-atomer og pKₐ for Glu-ligandene er med? Hvor ligger vann og hulrom bak Fe, og følger de resttypen ved posisjon 106 (Asn, Val, andre)? Er gropen mot yttersiden (sondradius 0,9–1,25 Å) robust?
- **Metode:** (1) Reduce/MolProbity-flips med H for 7URH (6 kjeder), 7USN (16), 8CU8 (to altlocs) og Gln19. (2) H-bondgraf rundt Asn106 og PROPKA/APBS for Glu23, Glu57, Glu60, Glu64 og His61. (3) For alle H-lignende 24-merer i PDB (de 15 deponerte i prosjektet pluss motivsøk rundt posisjon 106): vann og hulrom innen 8 Å bak Fe, sortert etter resttype ved 106. (4) CAVER 3.0.3 fra Asn106-lommen og Fe mot yttersiden og hulrommet, sondradius 0,7–1,4 Å, begge altlocs, med og uten H. (5) Koordinasjonsvakanse (7URH A: seks ligander, ND2 trans til His61, 171°).
- **Hva avgjør:** Gropen lukkes (under 0,7 Å) med H eller i minst én av tre FTN-modeller: N4 svekkes. Vann i ND2-posisjonen ved Val, Ile eller Leu og ligand ved Asn: N3 styrkes. Vannet følger metalltilstanden (3AJO ja, 7A6A nei), så tellingen må gjøres per metall. Asn106 innen 4 Å fra en ruteåpning: N1 og N2 er ikke avskrevet.
- **Risiko:** Statisk. Vann er ufullstendig modellert i røntgenmodeller, og lavoppløselige 24-merer har få vann. Sondevalg påvirker mye.
- **Poeng:** D 6 · M 6 · R 7 · T 4 → G 6 (5,75) · V 4 · **P 24** · Fase 0 · timer til 2 dager.

#### A4. QM-klynge (DFT) av Fe-setet med Asn106 i to orienteringer, Val og vann

- **Spørsmål:** Er amid-N på 2,44 Å fra Fe stabilt, eller bare amid-O? Hva koster erstatning av amidet med vann (N106V/A)? Gir Gln eller Asp en sterkere sjette ligand?
- **Metode:** Klynger på 100–150 atomer (Fe, Glu23, Glu57, Glu58, Glu103, His61, Gln137-modeller, 3–4 H₂O, Asn106-modell) med Cα-ankere fra 7URH A. Fe(II) høyspinn (S = 2), i tillegg Fe(III) (S = 5/2) og diferrisk antiferromagnetisk tilstand. Minst to funksjonaler pluss dispersjon og implisitt løsemiddel. xtb-forhåndsscreening kan gjøres lokalt på CPU.
- **Hva avgjør:** N-donor ustabil (dissosierer eller over 15 kcal/mol høyere enn O-donor; terskelen er et forslag): N3 krever snudd amid. O-donor ved 2,2–2,4 Å med liten energigevinst mot vann: Asn106 er svak ligand eller tuner. Utdata brukes som parameterkontroll for A5 (port 3 «Metall»).
- **Risiko:** Spinntilstand, funksjonalavhengighet og klyngeartefakter. Ikke direkte sammenlignbart med protein. Med bare 4 CPU-er faller R til 3.
- **Poeng:** D 6 · M 4 · R 5 · T 4 → G 5 (4,75) · V 4 · **P 20** · Fase 1 (xtb i fase 0) · 30 modeller × timer til døgn på 16–32 kjerner (grovt).

#### A5. FC-dimer-MD: apo, mono-Fe(II) og di-Fe(II) (FTN-2 villtype og N106V, FTN-1, HuHF)

- **Spørsmål:** Holder Fe···Asn106-kontakten og trans-rotameren i villtype? Setter N106V et vann i ND2-posisjonen, som i 3AJO? Reproduserer FTN-1 g−-rotameren? Finnes en sammenhengende vanntråd fra yttersiden til Asn106-lommen (N3, N4, N6)?
- **Metode:** L1-modell, pH 6,2-protonering, 150 mM NaCl, minste delmengde og to metallmodeller som beskrevet over. Observablene O1–O7 er registrert på forhånd. Betinget av port 2 «Struktur» (A1 og A2 er gjort, eller begge orienteringer kjøres) og port 3 «Metall».
- **Hva avgjør:** Forskjell villtype mot N106V på mer enn to standardavvik og minst 20 % i O2–O4: N3 og N4 støttes. Ingen forskjell i noen observabel: N3 og N4 mister MD-støtte, og A6–A8 bør ikke trappes opp for Asn106. Stor tidligfase-effekt av N106V (ΔΔG for Fe-binding over 3 kcal/mol) motsier forsøk og får kraftfeltet til å bli mistenkt.
- **Risiko:** Metallmodellens stabilitet. Plant amid snur ikke. Bare ett Fe per underenhet er modellert, så sted B må bygges. 100–200 ns er kort for rotamer-statistikk.
- **Poeng:** D 4 · M 4 · R 5 · T 4 → G 4 (4,25) · V 5 · **P 20** · Fase 1 · 5–20 GPU-døgn (grovt). Uten GPU: R 2.

#### A6. Trimer- og delbur-MD med eksplisitt vann og ioner (Fe²⁺ i innløpsruten, grop-hydratisering, Glu60)

- **Spørsmål:** Hvordan oppfører Fe²⁺ seg langs ruten kanalutgang → ferroksidasesenter (Glu131, Glu136, Lys132, Glu57, His61), og endrer N106V eller G60E/E60G kontaktmønsteret? Er gropen åpen i dynamikk (N4)? Fanger Glu60 Fe på hulromssiden (N7)?
- **Metode:** L2–L3, restraints på ytterkant, FTN-2 villtype, N106V, E60G, FTN-1 villtype og G60E, HuHF. 1–3 Fe²⁺ nær kanalutgangen, 3 replikater × 200–300 ns, observablene O3–O6.
- **Hva avgjør:** Glu57/Glu136-kontakt og rutefølging gjenskapes (kalibrering). Gropen er åpen i minst 20 % av frames i FTN-2 men ikke i N106V og HuHF: N4 støttes. Asn106 kommer aldri innen 5 Å fra Fe-posisjoner langs ruten: N1 og N2 svekkes.
- **Risiko:** Spontan Fe²⁺-passasje er sjelden på ns–µs. Kantrestraints påvirker dynamikken. Kraftfeltet overbinder trolig karboksylater.
- **Poeng:** D 4 · M 4 · R 3 · T 4 → G 4 (3,75) · V 5 · **P 20** · Fase 2 · 20–70 GPU-døgn (grovt). Betinget av port 3 «Metall», port 4 «Stabilitet» og port 5 «Effekt» (kap. 5).

#### A7. Hel 24-mer i eksplisitt vann (FTN-2 villtype, N106V, FTN-1, HuHF; apo og Fe-lastet)

- **Spørsmål:** Trengs hele buret (sammenhengende hydratisering, kobling mellom trefold, firefold og ferroksidasesenter) for å se effekter som delbur-MD ikke viser?
- **Metode:** L4, 4 systemer × 3 replikater × 200 ns, kanal- og FC-observabler som i A5 og A6.
- **Hva avgjør:** Nye effekter som ikke finnes i A6, for eksempel langdistansekobling mellom trefold og Asn106-lommen, betyr at det lønner seg. Ellers ingen merverdi.
- **Risiko:** Lav statistikk (ett bur per replika), vanskelig tolkning av kollektive effekter, lagring.
- **Poeng:** D 4 · M 4 · R 3 · T 3 → G 4 (3,5) · V 3 · **P 12** · Fase 2 · 20–80 GPU-døgn (grovt). Betinget av at A5 og A6 viser effekt (port 5 «Effekt»).

#### A8. Forbedret sampling og «retning»: PMF for Fe²⁺-innløp og Fe(III)-utgang (villtype mot N106V og G60E/E60G)

- **Spørsmål:** Endrer N106V barrieren for innløp eller utgang (N2, N1), eller bare Fe-bindingen (N3)? Deler Glu60 ruten (N7)?
- **Metode:** Stikoordinat langs rutene (≈ 20–27 Å fra kanalutgang til ferroksidasesenter, ≈ 12–20 Å fra senteret til hulrommet), umbrella sampling (40–60 vinduer × 20–50 ns), well-tempered metadynamikk eller string-metode, committor for portrester. Start med Fe²⁺-innløp for villtype og N106V. Fe(III) som bundet diferrisk kompleks med fast sammensetning.
- **Hva avgjør:** **N1 falsifiseres** hvis |ΔΔG‡(N106V)| er under 1 kcal/mol for Fe(III)-utgang og Asn106 aldri kommer innen 5 Å fra Fe-posisjoner langs ruten (port 7 «H1-test», kap. 5). N2 på samme måte for innløp. ΔΔG‡ på minst 2 kcal/mol med Asn106 i kontakt setter N1 og N2 opp igjen.
- **Risiko:** Tidsskala (sekunder mot µs), Fe(III)-hydrolyse, kraftfeltfeil på flere kcal/mol **[Ikke verifisert]**, stiavhengighet og konvergens. Eneste MD-forslag som direkte tar «retning».
- **Poeng:** D 3 · M 3 · R 2 · T 3 → G 3 (2,75) · V 6 · **P 18** · Fase 2 (Fe²⁺) og 3 (Fe(III)) · ≈ 10 GPU-døgn per PMF, 100–200 for seks med replikat (grovt).

#### A9. QM/MM eller ML/MM: Asn106-ligandering, protonoverføring og karboksylatskift

- **Spørsmål:** Kan en vanntråd fra gropen levere proton til Fe-bundet vann eller hydroksid (N4)? Hva er Asn106s bidrag til spinn og ladning i di-Fe(II) og di-Fe(III)?
- **Metode:** QM-region på 80–120 atomer (som A4) i MM-miljø fra A5, ps–ns med metadynamikk på proton- og Fe–Asn-koordinater, eller ML-potensial trent på DFT-data.
- **Hva avgjør:** Protonoverføring via gropen med barriere under ca. 10 kcal/mol (terskelen er et forslag), og N106V som blokkerer: N4 støttes.
- **Risiko:** Forskningsfront. Spinntilstander og statistikk. Forutsetter A4, A5 og QM/MM-kompetanse.
- **Poeng:** D 3 · M 2 · R 2 · T 3 → G 3 (2,5) · V 5 · **P 15** · Fase 3.

#### A10. Alkymisk frienergi (FEP/TI) av N106X og andreskall-bytter: Fe-affinitet og rotamer

- **Spørsmål:** Hvor mye endrer N106V/A/Q/D (og F105A, K104R, E108A; A105F, R104K, A108E) Fe(II)-bindingen i sted A (ΔΔG_bind) og balansen mellom trans og g− (ΔΔG_rot)? Forklarer andreskall-bytter rotamerforskjellen FTN-1/FTN-2 (N6)?
- **Metode:** L1-modell, 12–21 λ-vinduer × 5–20 ns × 3 replikater for to ledd (med og uten Fe). Ladningsendrende bytte (N→D) med korreksjon eller utelatt. χ1-umbrella eller metadynamikk for ΔΔG_rot.
- **Hva avgjør:** |ΔΔG_bind| på minst 2 kcal/mol for N106V: direkte ligand (N3). Nær 0: bare vannformidlet. Andreskall-bytte som forskyver ΔG_rot med minst 1 kcal/mol: N6.
- **Risiko:** Feil på 2 kcal/mol er vanlig **[Ikke verifisert]**. Metallparametre. Alkymi med metall er krevende. Forutsetter A5-modell og A4 for validering.
- **Poeng:** D 4 · M 3 · R 4 · T 3 → G 4 (3,5) · V 5 · **P 20** · Fase 2 · 10–20 GPU-døgn (grovt). Uten GPU: R 1.

*Delanalysens A3 (konservering og samvariasjon av posisjon 106 og gropen) er slått sammen med D2. A11 (kinetikk med Asn106-serie, andreskall-varianter og utgangsrute-kontroller) er slått sammen med C3, og A12 (tidsoppløst krystallografi av N106V) med C9. Det gjør at A-nummereringen hopper over 3, 11 og 12.*

### Spor B – Kanaler, dynamikk og protonering

Sporet kommer fra delanalyse B, som jeg har lest og redigert, men ikke gjentatt (utenom 8CU8-kontrollen under). Delanalysen er lagt ved i full lengde i `underlag/spor-b-kanaler.md`. Fire observasjoner styrer sporet.

1. **Ti ganger er bare 1,3 kcal/mol.** ΔΔG‡ = RT ln 10 = 5,6 kJ/mol = 1,34 kcal/mol ved 293 K **[Avledet]**. Det er mindre enn den systematiske feilen man må vente fra ikke-polariserbare Fe²⁺-kraftfelt for karboksylatbinding (flere kcal/mol, **[Ikke verifisert]**). Beregningene bør derfor lages som differanser mellom nære varianter med felles kraftfelt og med et robusthetsprogram på tvers av kraftfelt. Absolutte barrierer brukes bare som konsistenssjekk.
2. **Radier under 1 Å betyr ikke «for trangt for Fe²⁺».** Avstanden fra aksen til ringens oksygenatomer er 2,0–2,8 Å i 7USN og 7URH (delanalyse B, **[Strukturoppslag]**). Et delvis dehydrert Fe²⁺ med tre O-ligander passer i ringplanene. Kanalen er et metallbindende tunnelsystem og ikke et sterisk blokkert rør, og spørsmålet er energien ved å bytte vann mot ringligander. Det forklarer også hvorfor gjennomsnittspotensialet ikke følger hastigheten (rapp. III.2, punkt 5).
3. **FTN-1 er en «naturlig D127N/E130Q»-variant av froskeferritin.** FTN-nummereringen sammenfaller med froskeferritinens (avledet, en slutning fra nummereringen). Chandramouli et al. (2019) rapporterer i froskeferritin at ledning av Fe²⁺ krever to ioner, at et indre sted stabiliseres av D127, og at E130 kan være en selektivitetsport (sammendrag, **[Ikke verifisert]**, se spor C for kontroll). To-ion-mekanismen (B11) er derfor den skarpeste mekanistiske hypotesen for FTN-1 mot FTN-2, og den kan forklare HuHF D131N-effekten (rapp. I.9).
4. **FTN-1s pH-følsomhet kan stamme fra Glu131-ringen.** I en egen PROPKA-kjøring (protein-only 24-mer, ikke rapportens oppsett) har Glu131 i FTN-1 median pKₐ 6,2 (spenn 5,5–6,9 over kjedekopier) og i FTN-2 4,8 (4,0–5,6). Rapportens uidentifiserte 230 mV-forskjell mellom pH 6,2 og 7,0 (rapp. I.3) kan komme fra at et stort antall kjedekopier flipper mellom nøytral og ionisert tilstand når protoneringen settes med en hard terskel **[Hypotese]**. Jeg leste pKₐ-verdiene direkte fra delanalysens PROPKA-utdata (24 kjeder per modell) og fikk samme tall for Glu131 **[Strukturoppslag]**. Samme utdata gir høye medianverdier for innsnevringsrestene: Asp127 8,5 og Glu130 11,3 (spenn 5,4–12,6) i FTN-2, og Asp131 7,1 og Glu134 11,6 i HuHF. PROPKA regner dem altså som nøytrale ved pH 6,2. Programmet er usikkert for begravde karboksylater i trange porer (±1–2 pKₐ-enheter, **[Ikke verifisert]**), så dette er en følsomhetsanalyse og ikke et funn. Første sjekk er å lese `.propka`-filene i prosjektets arbeidsmappe (minutter), som er første trinn i B2a. Tabellen over verdiene ligger i `underlag/data/propka_ringrester.tsv`.

**Kontroll av kanalvariasjonen i 8CU8 (hovedforfatter).** Delanalysen omtaler åtte «uavhengige» trefoldskanaler i 8CU8 med Glu131-avstander til aksen fra 1,4 til 4,6 Å. Kontrollen av kjedekopiene viser at variasjonen kommer fra modelleringen og ikke fra uavhengige målinger: de 24 kjedene er praktisk talt identiske (Cα-RMSD høyst 0,015 Å), men Glu131 er modellert i tre konformasjoner (§2.1). Variasjonen er derfor en indikasjon på sidekjedens mobilitet, ikke et støygulv.

#### B1. Fe²⁺-PMF gjennom trefoldskanalen, ett ion (FTN-1, FTN-2, HuHF)

- **Spørsmål:** Skyldes hastighetsforskjellen frienergiprofilen for Fe²⁺ langs trefoldsaksen? Enten fordi Glu118-ringen i FTN-1 gir en innfangingsbrønn som er dårlig koblet til trangen, mens Gly118 i FTN-2 gir en åpen trakt, eller fordi Asn127/Gln130 gir et høyere eller dypere hinder enn Asp127/Glu130. Nullhypotese: ΔΔG‡(FTN-1 − FTN-2) < ca. 1 kcal/mol innen feilen.
- **Metode:** Paraplyprøvetaking langs aksen (0,5 Å-vinduer i z 40–62 Å) med koordinasjonstall for protein-O som andre variabel, siden ligandutveksling er langsom. Systemer: 7USN, 7URH, 8CU8, 3AJO og 7A6A. To protoneringsscenarier fra B2a, 0,15 M NaCl, tre replikater, 20–50 ns per vindu, MBAR. Kontroller: Mg²⁺ og Na⁺ i HuHF skal gi minima nær de deponerte stedene (3AJO z 48,5 og 54,6; 7A6A z 50,1), Fe²⁺ i vann skal gi koordinasjonstall 6 og Fe–O ≈ 2,1 Å, og tre Fe²⁺-modeller.
- **Hva avgjør:** (a) Barriere(FTN-1) − barriere(FTN-2) ≥ 1,3 kcal/mol, lokalisert i innfangings- eller trangområdet og robust over kraftfelt, støtter kanalhypotesen og sier hvilken ring. (b) Differanse < 1 kcal/mol over alle kraftfelt flytter vekten til FC og trinnene etter innpassasje. (c) HuHF-barriere ≫ 10 kcal/mol eller snudd rangering mellom kraftfelt gir ingen konklusjon.
- **Avhengigheter og risiko:** B2a, B3, B6a. Fe²⁺ overbindes trolig til karboksylat. Ligandutveksling gir hysterese. Én ion gir ingen ion–ion-skjerming (se B11).
- **Poeng:** D 6 · M 4 · R 4 · T 3 → G 4 (4,25) · V 6 · **P 24** · Fase 2 · 20–80 GPU-dager (grovt, **[Ikke verifisert]**). Uten GPU: R 1.

#### B2a. Koblet protonering: PB/MC-titrering, PROPKA-dekomponering og ladning-av-skann

- **Spørsmål:** Hvilke grupper bestemmer ringladningene ved pH 6,2–7,0, hvordan er de koblet til hverandre og til bundet Fe²⁺, og hvilke gir FTN-1s pH-følsomhet?
- **Metode (CPU):** (1) Les `.propka`-filene (Glu131-hypotesen over). (2) Gjenta rapportens åtte betingelser med brøkladninger i stedet for hard terskel. (3) PB/MC med kobling for alle titrerbare grupper (kandidater: PypKa, MCCE2, H++), ε₍protein₎ = 4 og 8–10 som følsomhetsanalyse. (4) Billige PB-kontroller i prosjektets oppsett: ladning-av for Glu167 i FTN-1 (mot His167 i FTN-2) ved firefoldsposisjon 166, et ladning-av-skann (PB er lineær i ladningene, så én enhetsladningsløsning per titrerbar rest gir hver rests bidrag til potensialet), og begge amidorienteringer for Asn127 og Gln130.
- **Hva avgjør:** Lokaliserer pH-følsomheten (Glu131-ringen) og Glu167-bidraget bak −142 mot −53 mV (rapp. II.3). Leverer protoneringsscenariene til B1 og B3. Kan svekke forklaringen «protoneringsmodellen avgjør rangeringen».
- **Risiko:** Den dielektriske modellen for vann i trange porer er usikker (±1–2 pKₐ-enheter for begravde karboksylatklynger, **[Ikke verifisert]**). Bruk som følsomhetsanalyse og ikke som punktestimat.
- **Poeng:** D 6 · M 5 · R 6 · T 4 → G 5 (5,25) · V 4 · **P 20** · Fase 0 · 1–3 dager.

#### B2b. Konstant-pH-MD i eksplisitt vann

- **Spørsmål:** Er ringene i FTN-2 og HuHF nøytrale (PROPKA) eller delvis ioniserte, og har Glu166-ringen −2 til −3 e fremfor −4 e?
- **Metode:** Kontinuerlig konstant-pH-MD med PME (Amber22 `pmemd.cuda`, parametre for Asp, Glu, His i ff14SB/ff19SB, eller λ-dynamikk i GROMACS), pH-replikautveksling over 5–6 pH-verdier, titrerbart sett = ringene pluss en 14 Å-sylinder rundt aksen. Fe²⁺ kan ikke titreres, så den egne serien plasserer Fe²⁺ ved ringsteder.
- **Hva avgjør:** Om ringenes pKₐ ligger nær pH 6–7. Hvis B2a viser at pKₐ ligger langt unna og at kobling mangler, bør den dyre varianten ikke prioriteres.
- **Risiko:** Finite-size-effekter og nettoladning i periodiske bokser, sampling av koblede ringer og Fe²⁺ utenfor parametreringen.
- **Poeng:** D 4 · M 3 · R 3 · T 3 → G 3 (3,25) · V 4 · **P 12** · Fase 3. Bare Glu166-ringen i et subsystem gir R 4.

#### B3. Likevekts-MD: radiusfordelinger, hydratisering og ensemble-elektrostatikk

- **Spørsmål:** Er den statiske forskjellen (flaskehals 0,61 mot 0,90 Å, bredere FTN-2-inngang) robust under termisk bevegelse, og konvergerer ulike startmodeller (3AJO mot 7A6A, 7URH mot 8CU8)? Rapporten ber om dette i I.2 og I.7.
- **Metode:** 7USN, 7URH, 8CU8, 3AJO og 7A6A som helt skall og som subsystem (trimer eller tetramer pluss naboer med restraints i randen), 3 replikater × 300–500 ns, uten Fe²⁺, to protoneringsscenarier. Mål fri radius per ring og flaskehals langs aksen (CAVER 3.0 støtter MD-trajektorier, rapp. 2.4), rotamerfordelinger for Glu131, Asp/Asn127, Glu/Gln130 og Glu/Gly118, vannantall og APBS på 100 øyeblikksbilder per system.
- **Hva avgjør:** Overlapper 5–95 %-intervallene for flaskehalsradius i FTN-1 og FTN-2 mer enn ca. 50 %, er den statiske forskjellen støy, og vekten flyttes til ligandkjemi (B1, B6a). Åpner ringene seg ofte for et dehydrert Fe²⁺ (fri radius ≥ 0,6 Å)? Konvergerer startmodellene?
- **Risiko:** Kraftfeltavhengig sidekjededynamikk. Krystallpakking i startmodellene kan gi hukommelse. B3 er en diagnose av sidekjedemobilitet og ikke av energetikk.
- **Poeng:** D 6 · M 6 · R 4 · T 5 → G 5 (5,25) · V 4 · **P 20** · Fase 1 · ca. 30 GPU-dager for helt skall og ca. 8 for subsystem (grovt).

#### B4a. Firefold: vannbesetning, dewetting og Glu166-ring (MD)

- **Spørsmål:** Er firefoldsporen våt, og er FTN-2s videre pore (fri radius 1,24–1,69 Å) mer våt enn FTN-1s (0,74 Å)? Hva gjør Glu166-ringen (pKₐ 6,2–6,6, nabo-avstand 3,8–4,1 Å) ved ulike protoneringstilstander? Hvorfor har mitokondrieferritin (LLH, 0,48 Å) trangere pore enn HuHF (LLH, 0,86 Å)?
- **Metode:** Subsystem (fire kjeder pluss naboer) og helt skall for 7USN, 7URH, 8CU8, 3AJO og 7O6D (humant mitokondrieferritin, Fe(II)-lastet i 3 min, røntgen 1,47 Å; finnes på PDB-speilet, men er ikke analysert), 3 × 500 ns, Glu166-ringen ionisert og to av fire protonert. Observabler: vanndensitet langs aksen, andel tid med sammenhengende vannsøyle, vannledninger og ionebelegg (3AJO har Mg²⁺ på firefoldsaksen).
- **Hva avgjør:** FTN-2 våt og FTN-1 tørr støtter rapportens firefoldshypotese (rapp. II.9). Begge tørre i over 95 % av tiden svekker protonkjedeforslaget. Begge våte med like hyppige vannledninger betyr at firefold ikke forklarer ti ganger.
- **Risiko:** Dewetting-kinetikk er langsom (µs), og hydrofobisiteten avhenger av kraftfeltet.
- **Poeng:** D 6 · M 5 · R 5 · T 5 → G 5 (5,25) · V 3 · **P 15** · Fase 1.

#### B4b. Firefold: protonoverføring (reaktiv MD eller QM/MM)

- **Spørsmål:** Kan en protonkjede gjennom firefoldskanalen fungere (Takahashi og Kuyucak 2003)?
- **Metode:** Bare hvis B4a viser vannledninger i minst 5–10 % av tiden: PMF for et overskuddsproton langs aksen med Glu166-ringen i to protoneringstilstander (MS-RMD/EVB eller SCC-DFTB3/MM). Avbryt hvis ledningssannsynligheten er under 5 %.
- **Poeng:** D 3 · M 2 · R 2 · T 3 → G 3 (2,5) · V 2 · **P 6** · Fase 3.

#### B5. Variantblokker, låst prediksjonsliste og retrospektiv kalibrering

- **Spørsmål:** Hvilke posisjonsblokker, ikke bare rapportens 118, 127, 130, 158 og 162, kan forklare ti ganger, og kan beregningsprotokollen reprodusere kjente varianteffekter før den brukes på ukjente?
- **Metode:** (1) Retrospektiv kalibrering: beregn D131N i HuHF mot mitokondrieferritin (Bugg et al. 2026a, rapp. I.9) og D131/E134-variantene fra Levi et al. (1996). Sammendraget oppgir at restene er byttet mot Ala + Ala eller Ile + Phe (**[Verifisert: sammendrag]**, ved eget søk og i delanalyse C), så D131A/E134A er ett av to sett. Rapportens A.3 sier at sammendraget ikke oppgir restene, og det bør kontrolleres mot fulltekst med B1- og B3-protokollen. Bestått hvis fortegn og relativ størrelse stemmer. (2) Prospektivt: bygg variantene i silico, kjør den billige B3- og B2a-skjermen for 16 kombinasjoner i et fraksjonelt faktorielt design, og B1 for ca. 6. (3) Lås `predictions_v1` (variantliste, metrikker, terskler, sannsynligheter) med dato og SHA-256 før produksjonskjøring (se F3). Blokkene står i avsnitt 7 og i delanalysen.
- **Hva avgjør:** Hvilken blokk som gir mesteparten av ΔΔG‡ (additivitet mot kooperativitet), om en «kanal-chimera» med alle 14 kanalposisjoner er tilstrekkelig, og om protokollen er til å stole på.
- **Risiko:** Kalibreringen har bare 1–2 datapunkter, og koordinatene til D131N-strukturene (9I1C, 9I1D og 9I1E) ligger ikke på PDB-speilet.
- **Poeng:** D 5 · M 5 · R 4 · T 4 → G 5 (4,5) · V 5 · **P 25** · Fase 0–1.

#### B6a. DFT-klynger og kraftfelt-benchmark for Fe²⁺

- **Spørsmål:** Hvor sterkt binder Fe²⁺ karboksylat sammenlignet med amid-O (Asp/Glu mot Asn/Gln), hvordan påvirker protonering bindingen, og hvilket kraftfelt reproduserer det?
- **Metode:** Klynger fra [Fe(H₂O)₆]²⁺ til [Fe(H₂O)₃(HCOO)₃]⁻ og tilsvarende med formamid, og ringmodeller (tre Asp127 og tre Glu130, Cα frosset) fra 7URH, 7USN og 3AJO. Høyspinn kontrollert eksplisitt, minst to funksjonaler med def2-TZVP og implisitt løsning som kontroll (ORCA, Psi4 eller PySCF). Utdata: ΔE for vann→ligand-bytte og bindingsavstander, brukt til å velge og tilpasse Fe²⁺-kraftfeltet for B1.
- **Hva avgjør:** Om kraftfeltets Fe–karboksylat-affinitet avviker mer enn ca. 3–5 kcal/mol fra DFT. Da må B1 tolkes med forbehold, eller kraftfeltet korrigeres.
- **Poeng:** D 6 · M 4 · R 5 · T 4 → G 5 (4,75) · V 4 · **P 20** · Fase 1.

#### B6b. Maskinlærte potensialer for Fe²⁺

- **Spørsmål:** Kan et fundamentmodell-potensial (UMA/OMol25-type) fjerne kraftfeltavhengigheten?
- **Metode:** Kontrolltest mot DFT-ΔE for [Fe(H₂O)₆]²⁺ → karboksylatbytte (innen ca. 2 kcal/mol), høyspinn-ordning og Fe–O-avstander. Deretter ML/MM-PMF for dehydrering i ringmodellen. Avbryt hvis kontrolltesten feiler eller spinn ikke håndteres.
- **Status:** Delanalysen så bare søkesammendrag, og modeller etter juni 2026 er ukjente. Validering av UMA viser større feil for metallkomplekser (sammendrag, **[Ikke verifisert]**).
- **Poeng:** D 3 · M 2 · R 2 · T 3 → G 3 (2,5) · V 4 (betinget) · **P 12** · Fase 3.

#### B7. Blandede FTN-1:FTN-2-kanaler (heteropolymerer, beregning)

- **Spørsmål:** Gir trefoldskanaler med 3:0, 2:1, 1:2 og 0:3 kopier ulike ringer (Asp127/Glu130 i 0–3 kopier), og er effekten additiv? Rapporten analyserte bare homopolymerer (rapp. I.8).
- **Metode:** Start fra 8CU8, muter enkeltkjeder til blandede ringer, og kjør B3-lignende MD og billig B1 for 2:1 og 1:2. Ryggradene er kompatible (132 av 168 identiske, §2.3).
- **Hva avgjør:** Gir én D127/E130-kopi allerede en brukbar bindingsring, forutsier modellen ikke-additiv hastighet, og blandede skall ville maskere forskjellen in vivo. Forsøkssiden er C4.
- **Poeng:** D 5 · M 5 · R 4 · T 3 → G 4 (4,25) · V 3 · **P 12** · Fase 3.

#### B8. Re-analyse av D131N-strukturene 9I1C, 9I1E og 9I1D

- **Spørsmål:** Mangler D131N et metallsted på trefoldsaksen som villtype har? Bugg et al. (2026a) skriver «forstyrret metallbinding» (rapp. I.6 og A.3).
- **Metode:** Koordinatene ligger ikke på PDB-speilet (HTTP 404, ikke avklart om de er utgitt etter 1. januar 2026 eller om IDene stemmer). Når de er hentet: kjør delanalysens ringskript og prosjektets rørledning (ring-ρmin og -z, Glu134-rotamer, ioner og vann på aksen, flaskehals, potensial).
- **Hva avgjør:** Metallsted(er) i villtype som mangler i D131N gir direkte strukturell støtte for at ringen binder metall. Ingen endring betyr at effekten er elektrostatisk eller dynamisk.
- **Poeng:** D 3 · M 6 · R 7 · T 4 → G 5 (5,0) · V 4 · **P 20** · Fase 0 (betinget av tilgang).

#### B9. Støygulv for flaskehalsradius i stor skala

- **Spørsmål:** Hva er spredningen i trefolds- og firefoldsradius mellom uavhengige bestemmelser av samme protein, og ligger 0,61 mot 0,90 Å (trefold) og 0,48 mot 0,86 Å (mitokondrieferritin mot HuHF, firefold) utenfor den?
- **Metode:** Bruk delanalysens liste over 160 HuHF-lignende oppføringer (pluss 149 L-kjeder) fra `pdb_seqres`. Filtrer til nominell villtype med oppløsning bedre enn 2,5 Å, last ned ca. 300 mmCIF-filer, bygg 24-merer med gemmi, og mål fri radius på aksen og ringmetrikker i tillegg til prosjektets plan-metode. Regresjon mot metode (røntgen mot kryo-EM), oppløsning, pH, metaller og romgruppe.
- **Hva avgjør:** Om den statiske flaskehalsforskjellen (svak støtte, rapp. I.2) og mitokondrieferritin-mot-HuHF-gåten (rapp. II.7) er innenfor støy. I så fall bør ikke MD av mitokondrieferritin prioriteres. Merk at det bare finnes én FTN-1-struktur, så FTN-1-støyen kan ikke testes direkte.
- **Risiko:** Heterogent utvalg (varianter, metallløsninger, krystaller ved pH 9) og et grovt k-mer-filter som ikke er validert.
- **Poeng:** D 5 · M 6 · R 6 · T 5 → G 6 (5,5) · V 3 · **P 18** · Fase 0 · 1–2 dager.

#### B10. Elastisk nettverk («poreånding»)

- **Spørsmål:** Er trefolds- og firefoldsåpningen koblet til skallets kollektive «pustemoder»?
- **Metode:** Anisotrop nettverksmodell på Cα i 8CU8 (3840 noder, cutoff 10–15 Å), projiser de 20 laveste modene på ring-Cα. Forkast hvis ingen sammenheng med MD-spredningen i B3. Metoden fanger ryggradsbevegelser og ikke rotamerbytter eller hydratisering, som styrer ringene.
- **Poeng:** D 6 · M 6 · R 7 · T 2 → G 5 (5,25) · V 2 · **P 10** · Fase 0 · 1–2 timer.

#### B11. To-ion-mekanismen (avansert prøvetaking)

- **Spørsmål:** Gjør to Fe²⁺ i kanalen at det ledende ionet forlater det indre karboksylatstedet billigere, og mangler FTN-1 det ene stedet fordi Asn127 og Gln130 ikke har karboksylat?
- **Metode:** To Fe²⁺ (pluss motioner), 2D-PMF over de to aksekoordinatene eller (z-sentrum, z-avstand) med well-tempered metadynamikk eller vektet ensemble, med FTN-1, FTN-2 og HuHF. Kontroller med Mg²⁺ og Zn²⁺ (E130-porten skal diskriminere, sammendrag, **[Ikke verifisert]**).
- **Hva avgjør:** Barrieren for det ledende ionet synker med minst 3 kcal/mol når ion nr. 2 er til stede i FTN-2 og HuHF, men mindre enn 1 kcal/mol i FTN-1: støtter to-ion-hypotesen som forklaring på ti ganger og D131N-effekten. Lik effekt i begge: forkastes.
- **Risiko:** Ion–ion-frastøtingen overdrives uten polarisering (Fe–Fe 4–5 Å). Metodeutvikling og svært høy kostnad. Avhenger av port 3 «Metall» og port 6 «Barriererealisme» (kapittel 5).
- **Poeng:** D 5 · M 3 · R 3 · T 3 → G 4 (3,5) · V 6 · **P 24** · Fase 2.

#### B12. Fe²⁺ i firefoldskanalen (negativ kontroll og alternativ vei)

- **Spørsmål:** Kan FTN-2s videre firefoldspore (Glu166-ring, 1,24–1,69 Å) slippe gjennom Fe²⁺ og være en uventet ekstra vei? Rapporten antar at trefold er eneste vei (rapp. II.1).
- **Metode:** Samme protokoll som B1 langs firefoldsaksen for FTN-1, FTN-2 og HuHF, kalibrert med Mg²⁺ mot 3AJOs firefoldssteder.
- **Hva avgjør:** Barriere i firefold ≫ trefold (forventet, siden de ytre 6–12 Å er upolare uten ligander) bekrefter antakelsen. Barriere sammenlignbar med trefold i FTN-2 men ikke i FTN-1 er overraskende og kan forklare ti ganger.
- **Poeng:** D 6 · M 4 · R 4 · T 4 → G 5 (4,5) · V 4 · **P 20** · Fase 2.

#### B14. Mucorales M1/M2-heteromerer (triage)

- **Spørsmål:** Kan M1 og M2 danne blandede 24-merer, og hva gjør det med kanalene? M1/M2 er ikke det samme som klade I og II (rapp. I.8).
- **Metode:** Komplekspredikering av trimere og tetramere med blandinger (AlphaFold-Multimer, AlphaFold 3 eller Boltz), positiv kontroll med hest- eller menneske-H:L-heteropolymerer og negativ kontroll med et fjernt par. Rangér etter ipTM og grensesnittenergi. Hvis plausible: bygg blandet 24-mer og kjør B3/B1-lett.
- **Risiko:** ipTM som samlingsprediktor er dårlig validert.
- **Poeng:** D 5 · M 5 · R 6 · T 3 → G 5 (4,75) · V 2 · **P 10** · Fase 3.

#### B15. Enkel 1D-mekanistisk modell med PMF→rate-bro

- **Spørsmål:** Hvilken kombinasjon av innfangingsbrønn, ringbindingsenergier og dehydreringskostnad gir ti ganger mellom FTN-1 og FTN-2, og hvilke målinger (pH-profil, Fe²⁺:O₂, N106V-forløp) ville skille dem?
- **Metode:** CPU-modell der ionet beveger seg mellom tre ringsteder (z fra delanalysens tabell 2.1) med elektrostatikk fra B2a, ligandbytte-energier fra B6a og to-ion-regel. Konverter PMF til rate (Smoluchowski-fangst pluss Kramers), gjør sensitivitetsanalyse, og lag forutsigelser for log k mot pH og for blokkvarianter.
- **Risiko:** Mange frie parametre kan tilpasses alt. Bruk modellen som designverktøy og til å se hva et forsøk kan måle, ikke som bevis. Overlapper med G1.
- **Poeng:** D 5 · M 5 · R 7 · T 3 → G 5 (5,0) · V 3 · **P 15** · Fase 0–1.

*B13 (tetthet og multikonformere for ringsidekjedene Asn127, Gln130 og Glu131) er slått sammen med A1.*

### Spor C – Forsøk som kan skille hypotesene

Sporet kommer fra delanalyse C (forsøksplanlegging og litteraturkontroll), som jeg har lest og redigert, men ikke gjentatt. Delanalysen er lagt ved i full lengde i `underlag/spor-c-eksperimenter.md`. Her er det planlegging, ikke utført arbeid. Alle forsøk forutsetter en samarbeidspartner med uttrykk og rensing, anaerob håndtering og stoppstrømning (§3.2). Uten en slik partner faller alle våte forslag til G rundt 2. Med stoppstrømning internt øker G med omtrent 0,25–0,5 for C1 og C3–C7. Tabell 14 sist i sporet viser hva hvert forsøk sier om hypotesene.

**Mubarak-betingelser** betyr i hele sporet: 50 mM MES pH 6,2, 150 mM NaCl, 20 °C, 2 µM skall, 48 Fe²⁺ per skall, A310 og O₂-elektrode (rapp. I.9). Avvik skal merkes.

**Felles kontroller i alle forsøk.**
- Villtype FTN-1 og FTN-2 hver dag, pluss HuHF (rask) og HuHF D131N (mangler rask fase, Bugg 2026a **[Verifisert: sammendrag]**).
- Prøve uten protein (autooksidasjon) og en FC-død variant (E58K/H61G i FTN, analog til HuHF E62K + H65G, Bou-Abdallah 2002 **[Ikke verifisert]**).
- Minst tre uavhengige proteinbatcher × tre tekniske replikater, kodede prøver og analyseplan fastlagt på forhånd.
- Fe²⁺ i høyst 1 mM HCl, kalibrert med ferrozin. Ingen fosfat eller citrat. Autooksidasjon øker bratt med pH og avhenger av bufferen (MES og HEPES langsommere, fosfat raskere, **[Ikke verifisert]**).

**Blokkene** er de samme som i §2.3 og i B5, med navn fra delanalyse B. Der navnet kan forveksles med en forslags-ID, skrives det «blokk A0» og «blokk A1» (forslag A1 i spor A er noe helt annet). Blokk A0 = N127D/Q130E; blokk A1 = blokk A0 + Y128F; blokk E = E118G (utvidet med Q119N, G115S, I116T, R120H); blokk X = E135D/H139K; blokk F = L158V/L162V (utvidet med A154V, E167H); blokk C = V22I, G60E, R104K, A105F, A108E; blokk S = de 17 distale posisjonene; blokk PROX = blokk A1 + E + X + F + C (19 posisjoner). Rekkefølgen i C2 følger PDB-konsensus (§2.4), som er en heuristikk og ikke evidens: blokk C, blokk A0/A1 og blokk X først, E deretter og F sist.

#### C0. Baseline-QC: er ti ganger reproduserbart? (port før alt annet)

- **Spørsmål:** Er forskjellen reproduserbar side om side, uavhengig av proteinbatch, aktiv fraksjon, jerninnhold, konsentrasjonsbestemmelse, buffer og autooksidasjon? Dette er H-ARTEFACT-testen.
- **Design:** FTN-1, FTN-2 og HuHF uttrykt og renset parallelt, minst tre batcher. SEC-MALS (eller nativ MS eller masse-fotometri), DSF og intakt masse. Jern per skall (ICP-MS, ellers ferrozin etter syre) pluss Cu, Zn og Mn. Konsentrasjon: ε₂₈₀ fra sekvens og aminosyreanalyse (FTN-2 har netto én Tyr mindre, **[Avledet fra differansekartet]**). Aktivt-sete-titrering. A310 ved 48 Fe/skall ved pH 6,2, 6,5 og 7,0, og MES mot MOPS. Slutt-pH måles.
- **Hva avgjør:** H-ARTEFACT forkastes når gapet er minst 4× i minst to batcher med lik samling og aktiv fraksjon. H-ARTEFACT støttes når gapet er under 3×, varierer mellom batcher eller aktiv fraksjon er ulik (normaliser per aktivt FC). Skiller ikke ENTRY, FOURFOLD, FC og RELEASE.
- **Risiko:** «Apo» er bare nominelt, siden ett Fe per FC er modellert (okkupans 0,80/0,50/0,50 i 7URH, 8CU8 og 7USN). Batchvariasjon.
- **Poeng:** D 4 · M 6 · R 4 · T 6 → G 5 (5,0) · V 4 · **P 20** · Fase 1 (skrivebordsdelen i fase 0). Er en port og ikke en prioritet etter P.

#### C1. Lastserie 12, 24, 48, 96 og 192 Fe²⁺ per skall

- **Spørsmål:** Er forskjellen en første-lasting-effekt, eller vokser den med lasting? Hvordan går Fe²⁺:O₂ fra 2:1 mot 4:1?
- **Design:** 2 µM skall. A310 (1 ms–1000 s), O₂ (elektrode eller optisk), peroksid (katalase og O₂-gjenvinning), Fe²⁺-forbruk (ferrozin-quench). Diferrisk peroksid (DFP, ca. 650 nm) i egne kjøringer ved 5 µM skall (ε₆₅₀ er liten, **[Ikke verifisert]**). Andre runde (2 × 48) etter platå. 192 Fe/skall krever 96–192 µM O₂ av ca. 0,25–0,28 mM oppløst, så bruk O₂-mettet buffer ved behov **[Ikke verifisert]**. Rapportens ε₃₁₀ er 2430 (FTN-1) mot 2670 (FTN-2) per Fe (rapp. I.9), og forskjellen på 9,9 % må korrigeres.
- **Motforestillinger til «48 Fe per skall er to per FC, så ti ganger gjelder første lasting»:** Aritmetikken stemmer **[Avledet]**. Men (i) 48 er kapasitet og ikke belegg: anaerob ITC på HuHF skal ha gitt bare ca. 12 bundne Fe²⁺ per skall ved pH 6,51 mot ca. 24 ved pH 7,0–7,5 (Bou-Abdallah 2002, **[Ikke verifisert]**), så ved pH 6,2 er FC ufullstendig besatt, og ulik Fe²⁺-affinitet kan se ut som ulik hastighet. (ii) Bolus og stokastisk fylling: det raske proteinet kan starte omløp før alt Fe²⁺ er bundet. (iii) A310 teller også Fe(III) som sitter i FC, og frigjøring vises først over 48 Fe/skall og i sen fase (N106V avviker først etter 10 s). (iv) 4:1 speiler mineraloverflate og H₂O₂-forbruk. «Første lasting» er en testbar prediksjon og ikke et gitt.
- **Hva avgjør:** Konstant k₂/k₁ ved og under 48 Fe/skall: tidlig trinn (ENTRY eller FC, skilles av C4 og C7). Gapet vokser med last, eller andre runde kollapser i ett av proteinene: RELEASE. Gapet vokser med last fordi mer H⁺ må ut: FOURFOLD **[Hypotese]**. Gapet under 3×: H-ARTEFACT.
- **Risiko:** O₂-utarming, Fe³⁺-autokatalyse, turbiditet, H₂O₂-sidereaksjoner, ε₃₁₀ som avhenger av hydrolysegrad. Forutsetter C0.
- **Poeng:** D 4 · M 6 · R 4 · T 5 → G 5 (4,75) · V 5 · **P 25** · Fase 1.

#### C2. Variantpanel i blokker, stoppstrøm under Mubarak-betingelser

- **Spørsmål:** Hvilken blokk bærer ti ganger? Lokaliser før enkeltpunkt.
- **Design:** FTN-1 med FTN-2-rester: blokk A0, E118G, Y128F (blokk A1), blokk E utvidet, X, C, F, pluss lukkekonstruktene PROX (19 posisjoner) og S (17). Omvendt i FTN-2 med FTN-1-rester. Blokk C kan deles i tre undergrupper som skiller rollene i Tabell 11: G60E (Glu60, N7), V22I og A105F (gropen mot yttersiden, N4 og N6) og R104K og A108E (grensesnittet mot naboen, N6). Minimum ca. 18 konstrukter og ca. 25–30 med par og «alle unntatt én». Rapportens liste dekker bare 5 av de 36 forskjellene (§2.3). Hver konstrukt: SEC (24-mer?), DSF, jern og aktiv fraksjon (C0). Avlesning: A310 ved 48 og 24 Fe/skall med Fe²⁺-start, og redningsandel f = Δlog₁₀(k)/1. Responderende konstrukter går videre i C1, C3, C6 og C7.
- **Hva avgjør:** Gevinst f ≥ 0,4 fra blokk A0, blokk A1 eller blokk X (og tilsvarende tap i omvendt retning): ENTRY. Gevinst fra blokk C: FC eller RELEASE (skilles av DFP og sen fase; G60E ligger på hulromssiden og 104/105/108 på yttersiden av Fe, §2.5–2.6). Gevinst fra blokk F: FOURFOLD. Blokk PROX med f ≥ 0,7 uten at noen enkeltblokk når 0,4: fordelt og additivt. PROX og omvendt PROX under 0,3: blokk S eller H-ARTEFACT (kjør S, C10 og C0 på nytt). Gevinst som ikke tilsvarer tap: epistase.
- **Hvorfor C og X står tidlig:** Rapporten refererer at D131/E134-substitusjonene i HuHF omtrent halverte jernopptaket (Levi et al. 1996, sammendrag). Hvis FTN-1 (Asn127/Gln130) tilsvarer «uten» karboksylat og FTN-2 (Asp127/Glu130) «med», er ladningseffekten alene i størrelsesorden 2× og ikke 10× **[Avledet, svak: annet protein, ukjent pH og jernbelastning]**. Det støtter å teste FC-blokken C og bro-blokken X sammen med A0, og ikke å anta at trefoldsladning alene bærer ti ganger.
- **Risiko:** Grensesnittposisjoner (104, 127, 130, 135, 154, 158, 162) kan forstyrre samlingen. Epistase. A105F og Y128F i feil bakgrunn. Gensyntese for 10–12 gener koster grovt 1–5 kEUR **[Ikke verifisert]**. Forutsetter at C0 har reprodusert gapet.
- **Poeng:** D 3 · M 5 · R 2 · T 6 → G 4 (4,0) · V 7 · **P 28** · Fase 2 (bestilling i fase 1). B5 gir det beregnede forhåndsvalget av blokker.

#### C3. Asn106-serien, andreskall-bytter og utgangsrute-kontroller (inkluderer delanalyse A sitt A11)

- **Spørsmål:** Hva gjør Asn106 (identisk i begge proteinene; Val i 31 av 41 H-lignende klynger og Asn i 5, §2.4)? Styres det av naboene 104, 105 og 108? Skiller mønsteret av effekter mellom N1 (utgang), N3 (tuning av FC), N4 (tilgang og proton), N6 og N7 (Tabell 11 i kapittel 6)?
- **Geometri:** Asn106 ligger på yttersiden av Fe (4,0 Å fra Fe, retningscosinus −0,95 bort fra hulrommet), mens His61, Glu57, Glu136 og Glu60 ligger på hulromssiden (§2.5–2.6). Asn106 som «stasjon» på veien FC → hulrom (forfatternes forslag) er derfor geometrisk lite sannsynlig **[Hypotese]**. Mer sannsynlig er andre-skall-kjemi (H-binding, protonoverføring eller en vei bort fra hulrommet), som kan gi N106V-avviket etter 10 s via endret regenerering av FC.
- **Design:** FTN-2 N106V (gjentas under identiske betingelser), N106A, N106D, N106Q, N106L og N106S, og samme serie i FTN-1. Andreskall-bytter: F105A, K104R og E108A (enkelt og tredobbel) i FTN-2, A105F, R104K og A108E i FTN-1, pluss E60G (FTN-2) og G60E (FTN-1). Positive utgangsrute-kontroller E57A og E136A (Behera og Theil, rapp. I.1). Reciprokt forsøk **[Forslag]**: V110N i HuHF (tilsvarer FTN Asn106). Stoppstrøm A310 fra 0,1 til 300 s ved 48 og 192 Fe/skall, DFP (≈ 650 nm i de første 0,01–10 s), O₂-elektrode (Fe²⁺:O₂ mot last), protonfrigjøring, D₂O-effekt (C6) og Fe²⁺-affinitet (C7). Eventuelt Mössbauer for Fe-binding.
- **Hva avgjør:** Effekt på DFP-dannelse eller -forfall, Fe-affinitet eller isotopeffekt: FC (N3). Bare sen fase eller andre runde påvirket: RELEASE, eller regenerering av FC. N106V endrer bare sen A310 og ikke DFP, E57A og E136A gir mye større effekt og er ikke additive: N1, men Asn106 ligger ikke på ruten, så effekten er mistenkt avledet. D₂O- eller pH-avhengig sen effekt som grop-varianter etterligner: N4. Effekt bare i FTN-2 som flyttes av 104/105/108: kontekstavhengig FC (N6). Ingen effekt: Asn106 har ingen rolle for ti ganger.
- **Risiko:** Sen fase overlapper mineral-autokatalyse. ND2 og OD1 kan være byttet (okkupans 0,80 i 7URH). Proteinstabilitet, spor av O₂, tvetydig flerfasefit. N106V finnes hos Mubarak-gruppen, de øvrige variantene må lages. Forutsetter C0. MD (A5, A10) prioriterer hvilke N106X som lønner seg. Uten lab: D 1 og R 1. Med variantene ferdige hos samarbeidspartner: D + 2.
- **Poeng:** D 3 · M 5 · R 3 · T 5 → G 4 (4,0) · V 7 · **P 28** · Fase 1 (N106V og tre varianter) og 2 (hele serien). Slått sammen fra C3 (D 3 · M 5 · R 3 · T 4 · V 6) og delanalyse A sitt A11 (D 2 · M 5 · R 4 · T 6 · V 7).

#### C4. Heteropolymer-titrering (hybridskall)

- **Spørsmål:** Sitter hastighetsforskjellen i hver underenhets FC, eller i kanalen som tre (trefold) eller fire (firefold) underenheter danner? Hver underenhet har én FC, én trefoldskanal (8 × 3 underenheter) og én firefoldskanal (6 × 4) **[Avledet fra symmetri]**.
- **Design:** Hybridskall med FTN-2-andel f = 0, 0,25, 0,5, 0,75, 0,9 og 1. (i) Dissosiasjon av rene proteiner (syre ved pH ca. 2, eller urea), blanding ved definert f og reassosiasjon ved pH-hopp til 7–8 (at begge proteinene reassosierer, er **[Ikke verifisert]**). (ii) Alternativt sam-uttrykk fra to plasmider (f er vanskelig å styre). Kontroller: f = 0 og f = 1 gjennom samme syresyklus, og **fysisk blanding** uten dissosiasjon ved samme f som referanse. **Tilfeldig samling** (binomial: P(n) = C(24,n) fⁿ (1 − f)²⁴⁻ⁿ) verifiseres med IEX, nativ PAGE, IEF eller to ortogonale etiketter (His og Strep) med sekvensiell pull-down. Nativ MS skiller trolig ikke blandede skall (masseforskjell ikke beregnet). Stoppstrøm under Mubarak-betingelser: globalt to-eksponentielt fit med faste k₁ (f = 0) og k₂ (f = 1). Amplituden A(f) av den raske fasen er hovedavlesning og initialraten sekundær.
- **Hva avgjør:** Se Tabell 13 under. Lineær A(f): hver FC for seg (H-FC, og RELEASE i den grad den sitter i underenheten). Konveks f³: kanalbegrenset trefold (H-ENTRY). f⁴: H-FOURFOLD. Konkav: ett raskt medlem er nok (ENTRY). Steilere enn f⁴: skallnivå og kooperativ nukleasjon (RELEASE). Modellene skiller seg med mer enn 2× ved f = 0,5 og 0,75, mer enn antatt forsøksvariasjon (ca. 20–30 %, **[Ikke verifisert]**). f³ og f⁴ skilles dårlig, så bruk C2 (F-blokken) for å skille trefold fra firefold.
- **Risiko:** (a) **Segregering** gir A(f) = f i alle modeller og ligner FC-begrenset, så fysisk-blanding-kontrollen og binomialtesten er avgjørende. (b) Syresyklus skader protein. (c) Heterogene skall gir flerfasekurver. (d) Heteropolymerer in vivo er ikke påvist **[Ikke verifisert]**. Forutsetter C0 og ortogonal verifisering av reassosieringen. B7 er den tilsvarende beregningen.
- **Poeng:** D 3 · M 3 · R 3 · T 5 → G 4 (3,5) · V 6 · **P 24** · Fase 2. Binomialsimuleringen og terskelverdiene kan forhåndsregistreres i fase 0.

**Tabell 13.** Forventet A(f) og relativ rate for fire modeller i C4. Rate = 1 + 9·A(f), med FTN-1 = 1 og FTN-2 = 10 [Avledet; tilfeldig binomial samling antatt].

| Modell | A(f) | Rate ved f = 0,25 / 0,5 / 0,75 |
|---|---|---|
| FC-begrenset (eller additivt kanalbidrag) | f | 3,3 / 5,5 / 7,8 |
| Trefold, tregeste medlem begrenser | f³ | 1,1 / 2,1 / 4,8 |
| Firefold, tregeste medlem begrenser | f⁴ | 1,0 / 1,6 / 3,9 |
| Trefold, raskeste medlem er nok | 1 − (1 − f)³ | 6,2 / 8,9 / 9,9 |
| Både FC og kanal | produkt, binomial summering (skript) | mellom |

#### C5. Direkte innpassasjemål

- **Spørsmål:** Passerer Fe²⁺ skallet ulikt raskt, uavhengig av oksidasjon?
- **Design:** (A, billig surrogat, kan gjøres i fase 1) Fe²⁺ bindes anaerobt med aldringstid fra 5 s til 30 min, deretter O₂-puls i stoppstrøm. DFP- eller A310-amplitude mot aldringstid måler da Fe²⁺-levering til FC uten fargestoff. (B) Fe²⁺-følsom indikator (slukkbar fluorofor, for eksempel calcein eller Mn²⁺-slukket fura-2, **[Ikke verifisert]**) innkapslet i apoferritin ved syredissosiasjon og reassosiasjon, i FC-inaktive bakgrunner (H61A, E58A/H61A eller E58K/H61G). Merk at E57A ikke er en ren FC-død bakgrunn i noen retning: HuHF E61A (= FTN Glu57) lot Fe²⁺-oksidasjonen være upåvirket (Bugg 2026b, **[Verifisert: sammendrag]**), mens E57A i froskeferritin reduserte DFP-dannelsen (Behera og Theil 2014, **[Verifisert: sammendrag]**). Forskjellen kan skyldes ulike proteiner, ulik avlesning (650 nm DFP mot samlet oksidasjon) og ulike betingelser **[Hypotese]**. Verifiser FC-død ved at rask fase og DFP forsvinner, og mål restaktivitet før bruk. Anaerobt, 2–20 Fe/skall.
- **Hva avgjør:** Innleveringstid ca. 10× lengre i FTN-1 og flyttet av blokk A0, E eller X: ENTRY. Lik innstrømning: ENTRY forkastes. Ulik reassosiering eller indikatorlekkasje: H-ARTEFACT.
- **Risiko:** Indikatoren binder innvendig eller Fe³⁺. Indre Fe-seter (Glu60, Glu136) fanger også Fe²⁺. Reassosiering er uprøvd for FTN.
- **Poeng:** D 2 · M 2 · R 2 · T 3 → G 2 (2,25) · V 6 · **P 12** · Fase 3 (trinn A i fase 1).

#### C6. Protonfrigjøring og D₂O-isotopeffekt

- **Spørsmål:** Er protonoverføring eller -utstrømning hastighetsbegrensende (firefold som protonkjede, Takahashi og Kuyucak, **[Verifisert: sammendrag]**), eller er den en del av FC-kjemien?
- **Design:** Stoppstrøm med pH-indikator i svak buffer (0,5–2 mM MES, indikator med pKₐ nær 6,2, **[Ikke verifisert]**), kalibrert in situ. H⁺/Fe og tidsforløp mot A310 og DFP. Bufferserie 5–100 mM ved konstant ionestyrke. D₂O 0–90 % (pD = pH-måler + 0,40, **[Ikke verifisert]**) på DFP-dannelse, DFP-forfall og sen fase, og proton-inventar hvis isotopeffekten er minst 2. Konstrukter: villtype, blokk F, blokk A0, blokk C, N106X og FC-død. Alternativt pH-stat.
- **Hva avgjør:** Isotopeffekt ≥ 2 og bufferavhengighet på sen fase, med H⁺-frigjøring som henger etter og følger blokk F: FOURFOLD. Isotopeffekt på DFP-forfall som følger blokk C eller N106X: FC. Isotopeffekt ≈ 1 og viskositetsfølsomhet: ENTRY (diffusjon). Ingen av delene: RELEASE eller H-ARTEFACT.
- **Risiko:** Fe³⁺-hydrolyse gir H⁺ i løsning. Svak buffer endrer kjemien. Spektral overlapp med 310 og 650 nm. Autooksidasjon er også isotopfølsom. Lav prior for FOURFOLD. Forutsetter stoppstrøm og C2 for blokk F og blokk A0.
- **Poeng:** D 4 · M 4 · R 3 · T 4 → G 4 (3,75) · V 5 · **P 20** · Fase 2.

#### C7. Fe²⁺-binding og -oksidasjon i FC (anaerob titrering og ITC), inkludert N106-variantene

- **Spørsmål:** Har FC ulik Fe²⁺-affinitet og støkiometri ved pH 6,2, eller ulik O₂-reaksjon fra forhåndsbundet Fe²⁺?
- **Design:** Anaerob ITC (3–5 µM skall, 1–2 mM Fe²⁺, 20–25 °C, MES eller MOPS ved pH 6,2, 6,5 og 7,0, 150 mM NaCl, blindtitreringer, FC-død). Utdata: n, K_d og ΔH. HuHF-anker: n ≈ 12 ved pH 6,51 og ≈ 24 ved pH 7,04–7,5 (Bou-Abdallah 2002, **[Ikke verifisert]**). O₂-start: Fe²⁺ bundet anaerobt, så O₂-puls, med DFP-k og -amplitude mot Fe/skall. Konstrukter: villtype, N106X og C (G60E, R104K/A105F/A108E).
- **Hva avgjør:** Ulik K_d eller n, eller ulik O₂-start-rate: FC. Lik O₂-start men ulik Fe²⁺-start: ENTRY (levering). Ulik n mellom proteinene ved samme pH: FC-belegg, eller ulik aktiv fraksjon (kontrolleres i C0). n under 24 i begge proteiner ved pH 6,2 er ikke i seg selv et artefakt, siden belegget ventes å falle med pH.
- **Risiko:** Hydrolysevarme, spor-O₂, bufferprotonering (bruk to buffere). Bare ett Fe per FC er modellert, så to-sete-modellen er dårlig bestemt. Forutsetter anaerob ITC eller hanskeboks, og C0.
- **Poeng:** D 4 · M 3 · R 4 · T 4 → G 4 (3,75) · V 5 · **P 20** · Fase 1 (villtype) og 2 (varianter).

#### C8. Kanalbindende metaller som sonder (Zn²⁺ og Tb³⁺)

- **Status:** Brukt på HuHF. Zn(II) og Tb(III) binder sterkt i trefoldskanalene (ett metallion i hver av de åtte) og svakt i blant annet FC og nukleasjonssetet, og kanalbesatt metall blokkerer mesteparten av jerntilgangen til FC (Bou-Abdallah et al. 2003, *J. Biol. Inorg. Chem.* 8:489–497, ITC, **[Verifisert: sammendrag]**). Redusert Tb-binding i kanalvarianter (Levi 1996, **[Verifisert: sammendrag]**). Metallene er ikke kanalspesifikke i alle ferritinlignende proteiner: de skal også binde i FC i Dps og i *P. furiosus*-ferritin (sekundære sammendrag, **[Ikke verifisert]**). Ingen data finnes for FTN-1 og FTN-2.
- **Design:** IC₅₀ for Zn²⁺ og Tb³⁺ (0,1–100 µM) mot raten ved 48 Fe/skall i FTN-1, FTN-2, konstrukter med blokk A0, E eller X og FC-død bakgrunn. Mn²⁺ som ikke-oksiderbar erstatning (ICP eller EPR).
- **Hva avgjør:** Sterk kanalbinding i FTN-2 (D127/E130), svak i FTN-1 (N/Q), og IC₅₀ som flytter seg med blokk A0: ENTRY (fangst). Lik IC₅₀: fangstversjonen av ENTRY svekkes.
- **Risiko:** Binder også FC, så FC-døde kontroller og ITC må være med. Blandet hemming. Metallforurensning. Tb-luminescens trenger aromat i nærheten (Y128F-forskjellen). Forutsetter C0. Chandramouli et al. (2019) har beregnet Zn²⁺ i trefoldskanalen, så resultatene kan sammenlignes.
- **Poeng:** D 4 · M 5 · R 3 · T 3 → G 4 (3,75) · V 3 · **P 12** · Fase 1. R er senket fra 4 til 3 fordi FC-døde kontroller og ITC må være med (delanalyse C, etter litteraturkontrollen).

#### C9. Struktur med Fe-belastning: krystall eller kryo-EM, eventuelt tidsoppløst (inkluderer delanalyse A sitt A12)

- **Design:** Gjenskap 7URH- og 7USN-krystallene. Anaerob Fe²⁺- eller Mn²⁺-bløtlegging (1 min, 20 min, 1 t, så O₂), anomale data over K-kanten (design som Pozzi 2015 for froskeferritin M og Bugg 2026b for HuHF, **[Verifisert: sammendrag]**). Alternativt kryo-EM (som 8CU8) av Fe-lastet apo. Villtype og N106V. Sammenlign okkupans i sted A og B, ekstra seter ved Glu57, Glu60 og Glu136, kanalseter og Asn106-miljøet. Bugg 2026b skal ha funnet tre ekstra Fe-seter i HuHF med Glu61 som ligand (**[Ikke verifisert]**; koordinatene 28KA m.fl. lå ikke på PDB-speilet).
- **Hva avgjør:** Sted B eller endret geometri: FC. Ekstra indre seter ved G60E-regionen: RELEASE. Ulike kanalseter: ENTRY. FOURFOLD: Pozzi et al. (2015) viste Fe²⁺-koordinasjon også i firefoldskanalene i krystaller av froskeferritin (sammendrag, **[Verifisert: sammendrag]**), så registrer Fe i begge kanaltyper. N106V som flytter Fe-fordelingen mot sted B eller hulromssiden, eller endrer vannet i ND2-posisjonen: N1 eller N3.
- **Risiko:** Strålestid. Krystallene tåler kanskje ikke bløtlegging. Pakking kan blokkere kanaler, og Lys104-kontakten til naboen kan endre dynamikken. Strålingsskade reduserer Fe(III). Fe-okkupansen er bare 0,5–0,8 i dag. Krever N106V-krystaller.
- **Poeng:** D 2 · M 3 · R 2 · T 5 → G 3 (3,0) · V 5 · **P 15** · Fase 3. Slått sammen fra C9 (D 3 · M 3 · R 2 · T 5 · V 5) og delanalyse A sitt A12 (D 1 · M 3 · R 1 · T 5 · V 6).

#### C10. HDX-MS: dynamikk i FTN-1 og FTN-2, apo og Fe-belastet

- **Design:** Villtype FTN-1 og FTN-2 (pluss 2–3 nøkkelkonstrukter), pD 6,2, 20 °C, 10 s–4 t. Peptider for trefold (115–131), firefold (154–167) og FC (57–61, 100–110). Apo mot Fe²⁺ anaerobt (eller Mn²⁺ eller FC-død mot oksidasjon).
- **Hva avgjør:** Høyere utveksling ved et kanalsegment i ett protein som følger blokken: ENTRY eller FOURFOLD (dynamikk). FC-segment: FC. Globalt, uten segmentmønster: blokk S (de distale posisjonene, som ingen av hypotesene i Tabell 1 peker ut) eller H-ARTEFACT.
- **Risiko:** Peptiddekning i et 24-mer, små forskjeller og Fe-induserte artefakter. Krever HDX-fasilitet og C0.
- **Poeng:** D 4 · M 4 · R 3 · T 4 → G 4 (3,75) · V 4 · **P 16** · Fase 2.

#### C11. Revers retning: Fe-frigjøring

- **Spørsmål:** Følger frigjøring fra lastet kjerne (48 og 500 Fe/skall dannet under Mubarak-betingelser) samme rangering?
- **Design:** Reduksjon (askorbat eller ditionitt) med Fe²⁺-chelator (bipyridyl eller ferrozin), A520 eller A562 over tid. FC-død og blokkvarianter. Kjernestørrelse kontrolleres.
- **Hva avgjør:** Rate som følger blokk A0 eller X: kanal (ENTRY, reversibilitet bare delvis). Rate som følger blokk C: RELEASE. Lik rate: ingen informasjon.
- **Risiko:** Avhenger av kjernestørrelse og krystallinitet. Reduksjon går ikke nødvendigvis via samme vei. Svak kobling til foroverkinetikken. Krever C0.
- **Poeng:** D 3 · M 5 · R 4 · T 3 → G 4 (3,75) · V 3 · **P 12** · Fase 2.

#### C12. Chaperone-levering (PCBP-lignende)

- **Spørsmål:** Overtar kanalen eller FC Fe²⁺ fra en jernchaperon annerledes enn fra fritt Fe²⁺, og endrer det ti ganger? PCBP1 som ferritin-chaperon og et *C. elegans*-homolog er **[Ikke verifisert]**.
- **Design:** Rekombinant chaperon (human PCBP1 eller ormehomolog) lastet med Fe²⁺ mot fritt Fe²⁺ (ligand for eksempel glutation, **[Ikke verifisert]**), apo-FTN-1 og -FTN-2 under Mubarak-betingelser, anaerobt. A310 og O₂.
- **Hva avgjør:** Gapet endres med leveringsmodus: ENTRY (inngangsgrensesnittet). Uendret: FC eller RELEASE.
- **Risiko:** Ukjent mekanisme. Chaperon–ferritin-binding in vitro er ikke bekreftet. Ligandartefakter.
- **Poeng:** D 2 · M 2 · R 3 · T 2 → G 2 (2,25) · V 3 · **P 6** · Fase 3.

**Tabell 14. Beslutningsmatrise: hva hvert forsøk sier om hypotesene.** ++ = skiller (ulikt forventet utfall), + = støtter eller svekker delvis, 0 = ingen informasjon, (P) = forutsetning.

| Forsøk | ENTRY | FOURFOLD | FC | RELEASE | ARTEFAKT |
|---|---|---|---|---|---|
| C0 baseline-QC | 0 | 0 | 0 | 0 | ++ (P) |
| C1 lastserie | + | + | + | ++ | + |
| C2 blokkpanel | ++ (blokk A0, A1, X) | ++ (blokk F) | ++ (blokk C) | + (blokk C: G60E) | ++ (ingen blokk redder) |
| C3 Asn106-serie | 0 | 0 | ++ | ++ | 0 |
| C4 heteropolymer | ++ (f³, konkav) | + (f⁴) | ++ (lineær) | + (skallnivå) | + (segregering) |
| C5 innpassasje | ++ | 0 | 0 | 0 | + |
| C6 H⁺ og D₂O | + (isotopeffekt ≈ 1) | ++ | + | 0 | 0 |
| C7 FC-binding og ITC | + (O₂-start lik) | 0 | ++ | 0 | + (ulik aktiv fraksjon) |
| C8 Zn²⁺ og Tb³⁺ | + | 0 | + | 0 | 0 |
| C9 struktur med Fe | + | 0 | + | + | 0 |
| C10 HDX-MS | + | + | + | 0 | 0 (S: ++) |
| C11 Fe-frigjøring | + | 0 | 0 | + | 0 |
| C12 chaperon | + | 0 | 0 | 0 | 0 |

### Spor D – Sekvens, evolusjon og strukturdata

Disse forslagene bruker åpne data og kan i hovedsak gjøres uten GPU og uten laboratorium. Flere av dem leverer prior og forutsetninger for sporene A–C.

#### D1. Lås og kvalitetssikre forskjellskartet (36 forskjeller)

- **Spørsmål:** Hvilke av forskjellene mellom FTN-1 og FTN-2 ligger i FC-skallet, i broen mellom kanalutløp og FC og i kanalene, og er blokkinndelingen robust mot valg av modell, terskel og symmetrikopi?
- **Metode:** Gjør oppslaget i vedlegg A til en skriftlig, låst definisjon etter malen rapporten bruker for firefoldsmotivet (rapp. I.5 og II.5, «Gjenstår»). Registrer koordinater, avstandsregler og tilordningsregler. Kjør på alle fem hovedstrukturene (7URH, 8CU8, 7USN, 3AJO, 7A6A) og på alle symmetrikopier. Legg til terskelfølsomhet (8, 10, 12 og 15 Å) og en uavhengig kontroll mot froskeferritin (3KA3, froske-M-ferritin med Mg²⁺, 1,40 Å, finnes på PDB-speilet **[Strukturoppslag]**).
- **Hva avgjør:** Ikke et hypotesevalg, men en forutsetning for blokkvariantene i C2 og for MD-oppsettene i A- og B-sporet. Utfallet er en fastlåst liste som senere forslag kan referere til.
- **Avhengigheter:** Ingen. Gir inndata til C2, A2 og F2.
- **Risiko:** HuHF-tilordningen er upålitelig utenfor FTN 1–135 og 158–165 (§2.3), så den må løses med strukturell superponering og ikke med sekvensjustering alene.
- **Poeng:** D 7 · M 7 · R 7 · T 6 → G 7 (6,75) · V 4 · **P 28** · Fase 0 · 1–2 dager.

#### D2. Taksonomisk oppløst konservering og samvariasjon for posisjon 106 og FC-skallet (inkluderer A3)

- **Spørsmål:** Går Asn106 sammen med bestemte naboer (Lys104/Phe105/Glu108 eller Arg104/Ala105/Ala108), med Glu60 eller Gly60, med restene som kler gropen mot yttersiden (Ile22, Tyr25, Gln82, Leu102, se A2) eller med bestemte grupper av organismer?
- **Metode:** Hent H-lignende ferritiner fra UniProt (Pfam PF00210) og eventuelt NCBI i stedet for bare PDB. Filtrer på EYEEHEQ i FC, og klassifiser i tillegg etter avvikende ligandsett og H- eller L-type. Lag justering med MAFFT, og tell resttyper ved 22, 25, 60, 82, 102, 104–108, 118, 119, 127, 128, 130, 135, 139, 158, 162 og 167 per taksonomisk gruppe. Ta med prosjektets 15 deponerte 24-merer og de 43 Mucorales-modellene (rapp. 2.6). Test samforekomst med Fishers eksakte test og med korreksjon for fylogenetisk avhengighet (for eksempel ved å telle uavhengige endringer på et tre). Valgfri utvidelse: direkte koblingsanalyse (DCA) for å finne posisjoner som samvarierer med 106.
- **Hva avgjør:** Om Asn106 er forbundet med en bestemt lokal kontekst (som i FTN-2), bare opptrer i bestemte grupper, eller er uavhengig av alt. Bare Asn106 i nematode-ferritiner gir en artsspesifikk rolle. Resultatet styrer om N106V skal testes i begge bakgrunner (C3) og hvilke naboer som må tas med i MD (A5 og A10).
- **Avhengigheter:** D1 (posisjonslisten).
- **Risiko:** UniProt-sekvenser er også skjevt utvalgt, og samvariasjon på få dusin uavhengige klader har liten statistisk kraft. Tilgang til UniProt og NCBI må avklares, siden denne sesjonen bare nådde et PDB-speil.
- **Poeng:** D 5 · M 7 · R 7 · T 5 → G 6 (6,0) · V 4 · **P 24** · Fase 0–1 · 2–4 dager.

#### D3. Nematodefylogeni, forfedrerekonstruksjon og seleksjonstest for ftn-1 og ftn-2

- **Spørsmål:** Er ftn-1 og ftn-2 en nematodespesifikk duplikasjon, og på hvilken gren har de 36 forskjellene oppstått? Er den forfedre-lignende varianten rask eller treg?
- **Metode:** Samle ftn-ortologer fra 30–100 nematodearter (for eksempel fra WormBase ParaSite). Bygg tre med IQ-TREE. Rekonstruer forfedresekvenser for noden som er felles for FTN-1 og FTN-2 (ASR). Test steds- og grenspesifikk seleksjon med HyPhy (aBSREL og MEME) eller codeml, og se om FC-skall-, bro-, tre- og firefoldsblokkene skiller seg. Lag en liste over «reverseringer» som setter FTN-1-rester tilbake til forfedretilstanden.
- **Hva avgjør:** Om FTN-1 har tapt en rask tilstand (da er reversering en naturlig test) eller FTN-2 har ervervet den. Forfedreproteinet kan i tillegg uttrykkes og måles sammen med variantpanelet i C2 som et tredje datapunkt.
- **Avhengigheter:** D1.
- **Risiko:** Gen-tre og ASR er følsomme for justering og modellvalg. Forfedrestatus bør bekreftes med flere modeller.
- **Poeng:** D 4 · M 5 · R 6 · T 4 → G 5 (4,75) · V 4 · **P 20** · Fase 1 · 1–2 uker.

*Vann- og hulromskartet bak Fe i alle H-lignende PDB-strukturer (tidligere D4) er slått sammen med A2.*

### Spor E – Mucorales (M1 og M2)

Rapporten behandler Mucorales som en sidegren: 49 sekvenser med Pfam-domenet PF00210 ble gruppert i M1 (28 sekvenser, ferroksidasemotiv EYEEHEQ, trefold HDDE[S/A/G/K], firefold LLQ), M2 (12 sekvenser, endret ferroksidasesenter og hydrofobe, His- og Lys-rike trefoldsringer) og ni øvrige (rapp. tab. 12). Gruppene M1 og M2 er ikke det samme som de upubliserte kladene I og II fra prosjekteierens gruppe, og tilordningene foreligger ikke i repoet (rapp. I.8). M1 har et HuHF-lignende karboksylatpar og kan brukes som en tredje datakilde for kanalhypotesene, mens M2 kan være en ikke-katalytisk L-lignende partner **[Hypotese, rapp. I.8]**. Heteropolymerprediksjonen for M1 og M2 ligger i B14.

#### E1. Avklar paret i M1 (Asp/Asp eller Asp/Glu)

- **Spørsmål:** Har M1 Asp131/Asp134 (som P3 og hovedrapporten sier) eller Asp131/Glu134 (som motivstrengen HDDE[S/A/G/K] tilsier), og er Asp122 til stede (rapp. I.8, A.2 punkt 2)?
- **Metode:** Åpne CSV-filene i `results/cross_species/` i prosjektets arbeidsmappe, og sammenlign sekvensjusteringens bokstaver med den strukturelle tilordningen for alle 28 M1-sekvensene ved HuHF 122, 131 og 134. Finn ut om avviket skyldes ulik prosedyre i P2 og P3, og samordne dem (se F2).
- **Hva avgjør:** Ikke et hypotesevalg, men om M1 regnes som en «HuHF-lignende» kontroll.
- **Avhengigheter:** Arbeidsmappen.
- **Poeng:** D 4 · M 7 · R 7 · T 7 → G 6 (6,25) · V 2 · **P 12** · Fase 0 · under én dag.

#### E2. Kartlegg M1 og M2 mot kladene I og II

- **Spørsmål:** Er M1 og M2 de samme gruppene som klade I og II, eller deler de hverandre på tvers?
- **Metode:** Når tilordningene til klade I og II foreligger, plasser M1- og M2-sekvensene på kladenes tre (for eksempel med EPA-ng eller ved å legge dem til justeringen). Beregn andelen som faller i hver klade, og test om M2 faller innenfor en egen klade.
- **Hva avgjør:** Om M2-hypotesen («ikke-katalytisk partner») kan prøves på kladenivå, og om motivforskjellene i trefold og firefold følger kladene.
- **Avhengigheter:** Upubliserte data fra prosjekteierens gruppe.
- **Poeng:** D 2 · M 6 · R 6 · T 5 → G 5 (4,75) · V 3 · **P 15** · Fase 0–1 (betinget av dataene).

#### E3. Bygg og relaksér M1- og M2-24-merer og beregn kanalene

- **Spørsmål:** Hvordan ser trefolds- og firefoldskanalene ut i M1 og M2, og passer M1 inn i mønsteret «karboksylatpar gir bred innpassasje»?
- **Metode:** Rapporten tilpasset AlphaFold-monomerene én for én til HuHF-24-meren uten relaksering (rapp. 2.6). Bygg i stedet et symmetrisk 24-mer fra en representativ M1- og M2-sekvens, minimer og kjør en kort relakserende MD, og mål kanalradius og potensial med prosjektets metode (rapp. 2.4 og 2.5) og med den enkle akse-metoden fra B3. Sammenlign med FTN-1, FTN-2 og HuHF.
- **Hva avgjør:** Om M1 plasserer seg som HuHF/FTN-2 (bred, karboksylat) eller som FTN-1, og om M2 har en trefoldskanal uten karboksylatpar. Det gir to ekstra datapunkter, men uten kinetikk er det bare en prior.
- **Avhengigheter:** F1 (rørledningen), B3 (felles målemetode).
- **Risiko:** Prediksjoner av sidekjedenes posisjoner i ringene er usikre, og oligomeriseringen av M2 er ukjent.
- **Poeng:** D 5 · M 5 · R 5 · T 4 → G 5 (4,75) · V 3 · **P 15** · Fase 1 · 1–2 uker.

#### E4. Uttrykk og karakterisering av M1, M2 og M1:M2

- **Spørsmål:** Danner M2 homopolymerer eller bare blandede skall med M1, og har M2 ferroksidaseaktivitet?
- **Metode:** Uttrykk representative sekvenser separat og sammen. Mål oligomerisering (SEC-MALS og nativ MS), Fe-binding og ferroksidasekinetikk (A₃₁₀ og O₂-forbruk) under samme betingelser som i Mubarak et al. (2023).
- **Hva avgjør:** Om M2-hypotesen holder, og om M1 kan brukes som en rask HuHF-lignende kontroll i variantforsøkene (C2).
- **Avhengigheter:** Samarbeidspartner med uttrykk og anaerob håndtering.
- **Poeng:** D 2 · M 4 · R 3 · T 5 → G 4 (3,5) · V 3 · **P 12** · Fase 2.

### Spor F – Metode og reproduserbarhet

Disse forslagene gjør arbeidet etterprøvbart og kan starte straks. De har lav verdi hver for seg, men de forhindrer at senere resultater bygger på uavklarte forutsetninger.

#### F1. Flytt arbeidsmappen til et versjonert repo og rett opp det som rapporten selv melder

- **Spørsmål:** Kan hele rørledningen kjøres av andre fra et rent repo?
- **Metode:** Legg `scripts/`, `config/`, `tests/` og `environment.yml` inn i et versjonert repo (rapp. A.4). Test installasjon fra `environment.yml` (ikke testet, rapp. 2.7 og III.3 punkt 8). Avklar hvorfor CAVER-profilen for 3AJO hadde 725 mot 726 punkter, selv om CAVER kjøres med fast startfrø (rapp. 2.7). Legg til tester for de tre filene som lages utenfor arbeidsflyten (`kinetics_evidence.csv` og de to kontrollene av randbetingelsene).
- **Hva avgjør:** Ikke et hypotesevalg. Det er en forutsetning for at beregningsforslagene (B, E3, F2) skal bygge på kode som andre kan kjøre.
- **Avhengigheter:** Arbeidsmappen.
- **Poeng:** D 5 · M 7 · R 7 · T 7 → G 7 (6,5) · V 3 · **P 21** · Fase 0 · 1–3 dager.

#### F2. Lås motivdefinisjonene og kjør en ny uavhengig test

- **Spørsmål:** Gir de skriftlige og låste definisjonene av trefolds-, firefolds- og FC-skall-posisjonene samme tilordning med begge prosedyrene (P2 og P3), også på strukturer som ikke er brukt til utviklingen?
- **Metode:** Skriv trefoldsmotivet ut med koordinater, tilordningsregel og kontroller, slik det er gjort for firefoldsmotivet (rapp. I.5, «Gjenstår»). Utvid med FC-skall-posisjonene fra vedlegg A (22, 60, 104–108, 128, 135 og 139). Samordne tilordningen i P2 og P3, og avklar avviket for 1EUM (rapp. II.8, A.2 punkt 3). Velg testsettet fra de 160 HuHF-lignende og 149 L-kjede-oppføringene i `underlag/data/huhf_lignende_oppforinger.tsv` og `underlag/data/andre_ferritiner_oppforinger.tsv`, og bruk bare strukturer som verken er brukt i utviklingen eller i etterprøvingen (rapp. II.8).
- **Hva avgjør:** Om motivene er robuste nok til å brukes i artssammenligning og variantdesign.
- **Avhengigheter:** D1.
- **Risiko:** Unntak som soyabønne His og *T. maritima* Gln ved F2 viser at regelen «F2 er alltid upolar» ikke holder (rapp. A.2 punkt 4). Testen bør rapportere unntakene og ikke tilpasse regelen til dem.
- **Poeng:** D 6 · M 6 · R 6 · T 5 → G 6 (5,75) · V 3 · **P 18** · Fase 0–1 · 3–5 dager.

#### F3. Felles forhåndsregistrert «forutsi-så-test»-logg

- **Spørsmål:** Hvordan unngår vi at resultatene fra A-, B-, C- og D-sporene tolkes etter at de er sett?
- **Metode:** Lag én fil `predictions_v0` med dato og SHA-256 per innføring. Hver rad har forslag-ID, variant eller system, målt størrelse, forventet retning og størrelse, sannsynlighet og forkastelseskriterium. B5 og prediksjonene PA0–PA16 fra spor A (`underlag/spor-a-asn106.md`) leverer de første radene. Endringer føres som daterte tillegg og ikke som overskrivinger.
- **Hva avgjør:** Ikke et hypotesevalg. Den gjør det mulig å si hvor ofte modellene har hatt rett, og beskytter mot etterrasjonalisering.
- **Avhengigheter:** Ingen.
- **Poeng:** D 7 · M 7 · R 7 · T 6 → G 7 (6,75) · V 3 · **P 21** · Fase 0 · 1 dag.

#### F4. Kinetikkdatabase for kalibrering

- **Spørsmål:** Hvor store er effektene av kjente kanal- og FC-varianter i ferritin, og hvordan skal modellene kalibreres mot dem?
- **Metode:** Utvid `kinetics_evidence.csv` (rapp. A.4) til en database med én rad per variant og studie: protein, variant, pH, temperatur, proteinkonsentrasjon, Fe per skall, målemetode, hastighet og kilde. Registrer om fulltekst og tilleggsmateriale er lest. Bruk bare sammenligninger innenfor samme studie, siden betingelsene varierer (rapp. I.9). Første kandidater er Mubarak et al. (2023), Bugg et al. (2026a, b), Levi et al. (1996) og Behera og Theil (2014). Databasen leverer retrospektive kontrollpunkter til B5.
- **Hva avgjør:** Ikke et hypotesevalg, men gir størrelsesordener for effekter som beregningene skal reprodusere.
- **Avhengigheter:** Litteraturverifisering i C (fulltekster og tilleggsmateriale).
- **Poeng:** D 4 · M 6 · R 4 · T 3 → G 4 (4,25) · V 3 · **P 12** · Fase 1 · 1–2 uker.

### Spor G – Divergente og langsiktige ideer

Her står ideer som kommer fra å se på problemet fra siden. De er mer usikre enn de øvrige sporene, og poengene er lave i gjennomførbarhet eller høye i risiko. G3 er unntaket og kan gjøres raskt.

#### G1. Fysiologisk regimemodell: betyr ti ganger forskjell noe ved lav Fe²⁺-tilførsel?

- **Spørsmål:** Forsøkene bruker 48 Fe²⁺ per skall og 2 µM protein, altså om lag 96 µM Fe²⁺ totalt **[Avledet]** (rapp. tab. 13). Hvilke trinn i mekanismen (innpassasje, binding, O₂-reaksjon, frigjøring) styrer hastigheten ved lav og jevn Fe²⁺-tilførsel, slik et dyr møter den?
- **Metode:** Bygg en enkel kinetisk modell med fire til seks trinn og hastighetskonstanter som kan tilpasses til Mubarak-dataene. Beregn hvilket trinn som begrenser ved ulike Fe²⁺-flukser og O₂-nivåer, og om en tidoblet forskjell i ett trinn gir merkbar forskjell i total omsetning ved lav fluks. Modellen kan kobles til B15 (PMF → rate) og til lastserien C1.
- **Hva avgjør:** Om hastighetsforskjellen er biologisk relevant, og hvilken type forsøk (rask kinetikk eller langsom lagring) som best avslører den.
- **Avhengigheter:** Ingen. Gir inndata til C1.
- **Risiko:** Mange frie parametre. Modellen er et designverktøy og ikke et bevis.
- **Poeng:** D 5 · M 6 · R 7 · T 3 → G 5 (5,25) · V 3 · **P 15** · Fase 0–1 · 2–4 dager.

#### G2. Stabilitetsforfiltrering av variantpanelet

- **Spørsmål:** Vil blokkvariantene i C2 (fem til ti samtidige substitusjoner) folde og sette seg sammen til 24-merer?
- **Metode:** Bruk invers foldning (for eksempel ProteinMPNN) og språkmodeller (for eksempel ESM) til å rangere hver variant, og beregn ΔΔG med et raskt verktøy (for eksempel FoldX eller Rosetta) på FTN-1- og FTN-2-strukturene. Kontroller grensesnittene mot nabounderenheter, siden posisjon 104 og flere av de distale posisjonene ligger i grensesnittet (§2.3). Marker varianter som forutsies ustabile, før de bestilles.
- **Hva avgjør:** Ikke et hypotesevalg, men reduserer risikoen for at forsøkene mislykkes av uinteressante grunner. Trolig mest nyttig for de store blokkene.
- **Avhengigheter:** D1 (blokkene) og B5 (variantlisten).
- **Risiko:** Stabilitetsprediksjon for multimutanter er upålitelig, og samsetning av 24-merer predikeres dårlig.
- **Poeng:** D 5 · M 5 · R 5 · T 3 → G 5 (4,5) · V 2 · **P 10** · Fase 1.

#### G3. Knock-in av utvalgte varianter i *C. elegans*

- **Spørsmål:** Har hastighetsforskjellen mellom FTN-1 og FTN-2 en fysiologisk følge? Endrer for eksempel ftn-1 G60E eller ftn-2 N106V jerntoleranse, jerninnhold eller vekst under jernmangel og jernoverskudd?
- **Metode:** Lag knock-in-linjer med CRISPR for noen få varianter som har gitt effekt in vitro. Mål jerninnhold (ICP-MS), vekst og overlevelse under definerte jernbetingelser. Bruk dobbeltmutanter som kontroll. Finn først ut hva som allerede er publisert om ftn-1 og ftn-2 i ormen **[Ikke verifisert]**.
- **Hva avgjør:** Om kinetiske forskjeller mellom varianter betyr noe i organismen. Svarer ikke på mekanismespørsmålet.
- **Avhengigheter:** Resultater fra C2 og C3 som velger variantene, og et ormlaboratorium.
- **Risiko:** *C. elegans* har to ferritiner, og de kan delvis overta for hverandre. Fenotypene kan derfor være svake.
- **Poeng:** D 2 · M 3 · R 2 · T 3 → G 3 (2,5) · V 4 · **P 12** · Fase 3.

## 7 Litteraturkontroll og åpne punkter

Rapporten har lest fulltekst av Mubarak et al. (2023) og Bugg et al. (2026a), og bare sammendrag av de øvrige kildene i tabell 2. Dette notatet har ikke åpnet noen kilde i fulltekst. Delanalyse C kontrollerte kildene mot søkesammendrag (tekst fra treffsidene i søkeverktøyet), og jeg gjentok søkene for de tre punktene som avviker fra rapporten (Bugg et al. 2026b, Levi et al. 1996 og Bou-Abdallah et al. 2003). Forsøk på å hente sidene direkte ga «vert ikke funnet» for seks verter (pubs.rsc.org, pmc.ncbi.nlm.nih.gov, findanexpert.unimelb.edu.au, ueaeprints.uea.ac.uk, www.ebi.ac.uk og minerva-access.unimelb.edu.au), siden miljøets nettverk bare slipper gjennom utvalgte verter. Fulltekstkontroll krever at disse vertene tillates. Kildene og kontrollstatusen er samlet i Tabell 15 (§7.2). Merket **[Verifisert: sammendrag]** betyr derfor at påstanden står i sammendraget, ikke at tall og betingelser er kontrollert.

### 7.1 Funn som avviker fra rapporten

1. **Bugg et al. (2026b).** Sammendraget sier at E61A i HuHF lar Fe²⁺-oksidasjonen være upåvirket, men at overføringen av Fe³⁺ ut av ferroksidasesenteret og kjernemineraliseringen er sterkt svekket. Rapporten nevner bare den siste delen (tabell 2, tabell 13 og A.3). Det er relevant for H-RELEASE: Glu61 (FTN Glu57) hører til en vei som er viktig for sene trinn og ikke for første oksidasjon. Sammendraget sier også at tre ekstra Fe-seter med Glu61 som ligand er funnet i tidsoppløst krystallografi.
2. **Levi et al. (1996).** Rapportens A.3 sier at sammendraget ikke oppgir hvilke rester som ble satt inn ved D131 og E134. Sammendraget slik søket viser det, oppgir at restene ble byttet mot Ala + Ala eller Ile + Phe. D131A/E134A er da ett av to sett, men det er ikke avgjort hvilket sett som ga «omtrent halvert» opptak. Rapportens lesning av størrelsen er heller ikke kontrollert.
3. **E57A er ikke en ren FC-død bakgrunn.** Behera og Theil (2014) fant at E57A (froske-M) reduserte dannelsen av diferrisk peroksid. HuHF E61A, som tilsvarer E57A (FTN + 4), lot Fe²⁺-oksidasjonen være upåvirket (Bugg 2026b). Forskjellen kan skyldes ulike proteiner, ulik avlesning (650 nm eller samlet oksidasjon) og ulike betingelser **[Hypotese]**. Bruk H61A, E58A/H61A eller E58K/H61G som FC-døde kontroller, og mål restaktivitet først.
4. **Bou-Abdallah et al. (Zn og Tb) er fra 2003.** Delanalyse C hadde først 2008. Riktig er *J. Biol. Inorg. Chem.* 8:489–497. Metallene er heller ikke kanalspesifikke i alle ferritinlignende proteiner.
5. **FTN-1/FTN-2-hybrider in vivo.** Søket ga verken støtte eller avkreftelse, så C4 tester en mulig og ikke en dokumentert situasjon. Begge genene uttrykkes i tarm (sekundærkilde).

### 7.2 Kontrolltabell

**Tabell 15.** Litteraturpåstander som dette notatet bygger på. «Sammendrag» betyr søkesammendrag. Tall fra rapporten som ikke står i sammendraget, regnes som **[Rapport]**.

| Kilde | Påstand som brukes | Kontrollert mot | Status | Merknad |
|---|---|---|---|---|
| Mubarak et al. 2023 (*Biochemistry* 62:1484–1496) | FTN-2 er ca. 10× raskere enn FTN-1, med identiske FC-seter. Forskjellene ligger i tre- og firefoldskanalene. N106V i FTN-2 senker reaktiviteten over lange tidsskalaer. Forfatterne foreslår Asn106 i jerntransport fra FC til hulrommet | Sammendrag | **[Verifisert: sammendrag]** | Betingelser (MES pH 6,2, 150 mM NaCl, 20 °C, 2 µM, 48 Fe²⁺/skall), tidspunkter (2 s og 10 s), ε₃₁₀ og hastighetskonstanter er **[Rapport]**. Fortegn og størrelse på N106V-avviket er ikke sett. Det er uklart hvilket protein «L-type-karakter over lengre tid» gjelder |
| Bugg et al. 2026a (*Dalton Trans.* 55:6844) | D131N opphever rask Fe²⁺-opptak i HuHF, mindre i mitokondrieferritin | Sammendrag (flere søk) | **[Verifisert: sammendrag]** | Hastighetskonstanter (7,9 ± 0,4 og 4,4 ± 0,1 × 10⁵ M⁻¹ s⁻¹ ved pH 6,5 og 25 °C) og PDB-koder (9I1C, 9I1D, 9I1E) er **[Rapport]**. Koordinatene finnes ikke på PDB-speilet (404) |
| Bugg et al. 2026b (*Angew. Chem. Int. Ed.*) | Tre ekstra Fe-seter med Glu61. E61A: Fe²⁺-oksidasjon upåvirket, Fe³⁺-overføring og mineralisering sterkt svekket | Sammendrag (delanalyse C og eget søk) | **[Verifisert: sammendrag]** | Se 7.1. Manuskriptet er under embargo til mai 2027. PDB 28JY, 28JZ, 28KA, 28KB, 28KC og 28LZ er ikke på speilet |
| Behera og Theil 2014 (*PNAS* 111:7925) | E57A og E136A (froske-M) senker DFP-dannelse og -nedbrytning og mineralakkumulering. E57 og E136 ligger mellom kanalkarboksylatene og enzymsetene | Sammendrag | **[Verifisert: sammendrag]** | Tall, betingelser og nummereringsnøkkel er ikke sett |
| Levi et al. 1996 (*Biochem. J.* 317:467) | D131 og E134 byttet mot Ala + Ala eller Ile + Phe. Opptaket reduseres. His118 og Cys130 påvirker Tb-binding og jerninkorporering | Sammendrag (delanalyse C og eget søk) | **[Verifisert: sammendrag]** | Se 7.1. «Omtrent halvert» er rapportens lesning |
| Takahashi og Kuyucak 2003 (*Biophys. J.* 84:2256) | Trefoldskanalen er veien for Fe²⁺. Firefoldskanalen er praktisk talt ugjennomtrengelig, kanskje unntatt protoner | Sammendrag | **[Verifisert: sammendrag]** | Rene elektrostatikkberegninger. Protonkjeden er et forslag og ikke målt |
| Chandramouli et al. 2016 (*J. Biol. Chem.* 291:25617) | MD, mutagenese og kinetikk i froskeferritin. Trefoldskanalen er eneste jernpermeable kanal i virveldyrferritiner. Varianter: E130A, D127A/E130A/S131A og en sur firefoldsvariant | Sammendrag | **[Verifisert: sammendrag]** (delvis) | Målte størrelser og effekter er ikke sett |
| Chandramouli et al. 2019 (*BBA Gen. Subj.* 1863:472) | Beregnet Fe²⁺, Mg²⁺ og Zn²⁺ gjennom trefoldskanalen. Ledning krever to Fe²⁺. E130 kan være selektivitetsport | Sammendrag | **[Verifisert: sammendrag]** (innhold) | Tidsskrift og sider er ikke bekreftet. Grunnlaget for B11. Bare beregninger |
| Bou-Abdallah et al. 2003 (*J. Biol. Inorg. Chem.* 8:489) | Zn(II) og Tb(III) binder sterkt i hver av de åtte trefoldskanalene i HuHF, og svakere i FC og andre seter. Kanalbesatt metall blokkerer det meste av jerntilgangen til FC | Sammendrag (delanalyse C og eget søk) | **[Verifisert: sammendrag]** | Brukes i C8. Ikke sitert i rapporten |
| Bou-Abdallah et al. 2002 (*Biochemistry* 41:11184) | ITC: ca. 12 bundne Fe²⁺ per skall ved pH 6,51 og ca. 24 ved pH 7,04–7,5. E62K + H65G fjerner FC-binding | Søkesammendrag tidligere i økten, bare tittelen i dag | **[Ikke verifisert]** | Brukes som anker i C1 og C7 |
| Pozzi et al. 2015 (*Acta Cryst. D* 71:941) | Tidsoppløst anomal diffraksjon i froske-M: Fe²⁺ i enzymsetene og ulike Fe²⁺-koordinasjoner i både tre- og firefoldskanalene | Sammendrag | **[Verifisert: sammendrag]** | Ikke sitert i rapporten. Metallet og PDB-kodene er ikke kontrollert. Svekker «firefold er ugjennomtrengelig» |
| Turano et al. 2010 (*PNAS* 107:545) | NMR: Fe(III)-vei fra FC til hulrommet, ca. 20 Å, inne i firehelixbunten | Sammendrag | **[Verifisert: sammendrag]** | Ikke sitert i rapporten. Gjelder Fe³⁺-veien. Proteinart er ikke sett |
| Shi et al. 2008 (*Science*) og Leidgens et al. 2013 (*J. Biol. Chem.*) | PCBP1 og PCBP2 som cytosolske jernchaperoner for ferritin | Sammendrag | **[Verifisert: sammendrag]** | Bare pattedyrceller og gjær. Ormehomolog ikke funnet i tre søk. C12 er derfor **[Ikke verifisert]** |
| Romney et al. 2011 (*PLoS Genet.*) | HIF-1 undertrykker ftn-1 og ftn-2 ved jernmangel via en IDE, og ELT-2 trengs for tarmuttrykk | Sammendrag | **[Verifisert: sammendrag]** | Bakgrunn for G1 og G3. Ikke relevant for kinetikken in vitro |
| Chandramouli-nummerering (FTN-1 som «naturlig D127N/E130Q») | FTN-nummereringen sammenfaller med froskeferritinens | Egen slutning | **[Avledet]** | Må kontrolleres mot fulltekst og en justering av froskesekvensen |

### 7.3 Det som ikke er kontrollert

- Fulltekst for alle kilder i tabellen over (bortsett fra Mubarak og Bugg 2026a, som rapporten har lest).
- Mubarak 2023: metoder og betingelser, N106V-tidspunktene, hastighetskonstanter i SI, hvilket protein «L-type-karakter» gjelder, og påstanden om at Val står hos de fleste andre arter (delanalyse A så den i et søkesammendrag, men den er ikke brukt som premiss. Den egne PDB-tellingen i §2.4 viser Val i 31 av 41 H-lignende klynger).
- Bugg 2026a: hastighetskonstanter, betingelser og PDB-tilordning, og om den raske fasen mangler helt.
- Bugg 2026b: alt utover sammendraget, og om «oksidasjon upåvirket» gjelder DFP (650 nm) eller bare samlet Fe²⁺-forbruk.
- Behera og Theil: tall, betingelser og nummerering. Levi: størrelsen på effekten og hvilket sett som gir hva. Chandramouli 2016: målte størrelser. Chandramouli 2019: tidsskrift, bind og sider.
- Zn²⁺ og Tb³⁺: Kᵢ eller IC₅₀, støkiometri, og alle data for FTN eller ormeferritiner. PCBP: ormehomolog og om levering skjer via trefoldskanalen. Pozzi 2015: metall og PDB-koder. Turano 2010: proteinart.
- **Verktøyverdier fra delanalysene.** 12-6-4-parametre for Fe²⁺ og Fe³⁺, MCPB.py-støtte for Fe-sentre, alle ns/dag, GPU-døgn og atomtall for modellstigen, FEP-feil (ca. 2 kcal/mol), DFT-terskler, spinntilstander, Fe³⁺-hydrolyse ved pH 6,2, ≈ 650 nm for diferrisk peroksid, ε₆₅₀, O₂-løselighet og isotopeffekt-forventninger er fra hukommelse, søkesammendrag eller grove anslag og er **[Ikke verifisert]**.

## 8 Begrensninger

Dette notatet er en brainstorm med poengsetting og ikke et resultat. Rapporten er ikke endret.

1. **Poengene er skjønn.** Regn med ±1 på hver delskår. P er et produkt og forsterker feil, så rangeringen etter P er en pekepinn og ikke en fasit. Grunnforutsetningene (én arbeidsstasjon med 1–4 GPU-er, ingen egen våtlab, åpne databaser tilgjengelige) står i §3.2. Endres de, endres tallene som i Tabell 5.
2. **Strukturoppslaget er statisk og lite.** Det bygger på deponerte modeller, med én FTN-1-struktur (7USN) og ett Fe per underenhet (okkupans 0,5–0,8). Oksidasjonstilstanden i krystallene er ikke bestemt. Jeg har ikke undersøkt elektrontettheten. Strukturfaktorene til 7URH og 7USN har ikke kartkoeffisienter, så re-raffinering kreves (A1). At ND2 ligger 2,44 Å fra Fe i 7URH kan derfor skyldes at amidet er snudd eller at modellen er feil.
3. **PDB-konsensusen er skjev.** Utvalget har mye menneske, hest, mus og bakterier, og klyngerepresentantene kan være varianter. Tallene sier noe om hva som er vanlig i PDB og ikke i ferritinfamilien, og er ingen evolusjonær analyse. Tilordningen mot HuHF er upålitelig for FTN 136–157 og 167, så seks forskjeller er holdt utenfor tellingen.
4. **Delanalysene er lest og redigert, ikke gjentatt.** Det jeg har kontrollert selv, er: Fe–Asn106-avstandene og den radielle geometrien i 7URH, 8CU8 og 7USN (spor A), kjedekopiene i 8CU8 (bare 8CU8 er undersøkt), vannet ved ND2-posisjonen i 3AJO og 7A6A, PROPKA-medianene for Glu131 (leste utdatafilene, kjørte ikke PROPKA på nytt), og at 3KA3 og 7O6D finnes på PDB-speilet. Alt annet er delanalysenes egne resultater, merket som sådan: den grove ruteanalysen (sondradius ±0,3 Å, uten H-atomer), flip-heuristikken, vanntrådene, ringmålene, antall PDB-oppføringer i kanalsporet (k-mer-filter, ikke validert), og alle kostnadsanslag.
5. **Verktøyverdier er fra hukommelse eller søkesammendrag.** Det gjelder 12-6-4-parametre for Fe²⁺ og Fe³⁺, MCPB.py-støtte for Fe, ns/dag og GPU-døgn for modellstigen, FEP-feil, DFT-terskler, spinntilstander, Fe³⁺-hydrolyse, ≈ 650 nm og ε₆₅₀ for diferrisk peroksid, O₂-løselighet, isotopeffekter og kostnaden for gensyntese. Terskelverdiene i portene er forslag.
6. **Litteraturen er lest som sammendrag.** Ingen kilde er åpnet i fulltekst i denne sesjonen (kapittel 7). Seks verter ga «vert ikke funnet», og fulltekstkontroll krever at de tillates i miljøets nettverk. Tallene fra Mubarak et al. (2023) og Bugg et al. (2026a) er hentet fra rapporten.
7. **Sannsynlighetene er subjektive.** Priorene for rollene N1–N7 og prediksjonene PA0–PA16 og P1–P6 er ikke kalibrert og er laget før nye data. De er ikke resultater.
8. **Det som mangler i repoet.** Prosjektets arbeidsmappe (rørledning, rådata og filer, rapp. A.4), Mubarak-SI og de upubliserte kladene I og II ligger ikke i repoet. Forslag som bygger på dem, har fått lavere D (E1, E2, F1, F2, F4, B2a). Koordinatene til D131N-strukturene (9I1C, 9I1D og 9I1E) og til Bugg 2026b (28JY, 28JZ, 28KA, 28KB, 28KC og 28LZ) lå ikke på PDB-speilet (404), så B8 er betinget av tilgang.
9. **Mekanismen er ikke avgjort.** Notatet foreslår hvordan hypotesene kan skilles, ikke hvilken som er riktig. Det som er sagt om «retning» for Asn106, er en strukturell observasjon (Asn106 ligger bak Fe sett fra hulrommet) og en rangering av roller, ikke en påvisning.
10. **Dato.** Alt er gjort 17.–18. desember 2026, og rapporten er datert 17. desember 2026. PDB-speilet har datostempel 1. januar 2026, så strukturer utgitt senere er ikke med.

## Vedlegg A. Alle 36 forskjeller mellom FTN-1 og FTN-2

Tabell A1 er laget av `strukturoppslag/skript/make_diff_table.py` fra justeringen av FTN-1 og FTN-2 og fra PDB-konsensusen (kapittel 2). Alt er **[Strukturoppslag]**.

- **FTN** er posisjonen i FTN-nummereringen (`auth_seq_id` i 7URH, 7USN og 8CU8).
- **d(Fe), d(3-fold) og d(4-fold)** er minste tungatomavstand fra resten til Fe eller til symmetriaksen i 8CU8, i Å, midlet over kjedene. Alle tungatomer i resten teller, også ryggraden. For posisjon 60 er derfor d(Fe) 7,2 Å (ryggraden), mens karboksylatet i Glu60 (FTN-2) ligger 11,2 Å fra Fe.
- **Blokk** er satt med terskel 12 Å: FC-skall (≤ 12 Å fra Fe), bro (≤ 12 Å fra både Fe og trefoldsaksen), trefold og firefold (≤ 12 Å fra aksen), og distal (resten).
- **HuHF-ekvivalent** er resten i HuHF på posisjonen som tilsvarer FTN-posisjonen, med merknad om HuHF har samme rest som FTN-2 eller FTN-1 («ingen» betyr en tredje rest). «Usikker tilordning» betyr at tilordningen mot HuHF ikke er pålitelig (FTN 136–157 og 167).
- **Klynger (av 41)** er antall av de 41 H-lignende klyngene i PDB som har FTN-1-resten og FTN-2-resten på posisjonen. «Vanligst» er den hyppigste resten. **Sjeldnest** sier hvilken av de to restene som forekommer i færrest klynger.

**Tabell A1.** De 36 forskjellene.

| FTN | FTN-1→FTN-2 | Blokk | d(Fe) Å | d(3-fold) Å | d(4-fold) Å | HuHF-ekvivalent | Klynger (av 41) med FTN-1-resten / FTN-2-resten | Sjeldnest |
|---|---|---|---|---|---|---|---|---|
| 10 | D→S | distal | 21,0 | 19,7 | 53,3 | Q14 (ingen) | D 4 / S 5 (vanligst E 12) | FTN-1 |
| 22 | V→I | FC-skall | 6,8 | 22,3 | 36,6 | L26 (ingen) | V 4 / I 2 (vanligst L 15) | FTN-2 |
| 35 | A→F | distal | 17,9 | 33,5 | 25,6 | Y39 (ingen) | A 7 / F 6 (vanligst Y 9) | FTN-2 |
| 36 | H→Y | distal | 19,6 | 36,3 | 22,3 | Y40 (= FTN-2) | H 3 / Y 30 (vanligst Y 30) | FTN-1 |
| 42 | I→V | distal | 24,3 | 39,2 | 17,1 | V46 (= FTN-2) | I 6 / V 23 (vanligst V 23) | FTN-1 |
| 45 | R→P | distal | 20,9 | 31,1 | 15,0 | K49 (ingen) | R 2 / P 10 (vanligst K 18) | FTN-1 |
| 60 | G→E | FC-skall | 7,2 | 17,9 | 30,0 | E64 (= FTN-2) | G 2 / E 28 (vanligst E 28) | FTN-1 |
| 68 | I→V | distal | 13,1 | 14,2 | 41,6 | L72 (ingen) | I 1 / V 3 (vanligst Y 18) | FTN-1 |
| 70 | A→N | distal | 17,5 | 20,6 | 45,1 | N74 (= FTN-2) | A 1 / N 27 (vanligst N 27) | FTN-1 |
| 71 | V→L | distal | 18,8 | 15,3 | 42,9 | Q75 (ingen) | V 1 / L 2 (vanligst K 12) | FTN-1 |
| 77 | A→V | distal | 16,5 | 26,7 | 47,4 | F81 (ingen) | A 1 / V 13 (vanligst V 13) | FTN-1 |
| 78 | M→L | distal | 14,9 | 27,3 | 44,1 | L82 (= FTN-2) | M 1 / L 38 (vanligst L 38) | FTN-1 |
| 80 | N→D | distal | 15,5 | 31,4 | 43,5 | D84 (= FTN-2) | N 1 / D 21 (vanligst D 21) | FTN-1 |
| 86 | K→N | distal | 18,6 | 37,1 | 29,8 | C90 (ingen) | K 5 / N 5 (vanligst R 10) | lik |
| 92 | V→A | distal | 19,5 | 34,2 | 16,2 | G96 (ingen) | V 1 / A 5 (vanligst G 16) | FTN-1 |
| 94 | E→K | distal | 18,2 | 34,2 | 20,0 | N98 (ingen) | E 13 / K 2 (vanligst E 13) | FTN-2 |
| 104 | R→K | FC-skall | 9,8 | 21,0 | 30,2 | K108 (= FTN-2) | R 5 / K 26 (vanligst K 26) | FTN-1 |
| 105 | A→F | FC-skall | 9,3 | 21,2 | 33,8 | N109 (ingen) | A 3 / F 6 (vanligst N 11) | FTN-1 |
| 108 | A→E | FC-skall | 10,4 | 17,1 | 37,1 | Q112 (ingen) | A 3 / E 5 (vanligst Q 25) | FTN-1 |
| 115 | G→S | trefold | 16,2 | 9,6 | 45,7 | K119 (ingen) | G 2 / S 6 (vanligst K 16) | FTN-1 |
| 116 | I→T | trefold | 17,6 | 11,2 | 48,0 | L120 (ingen) | I 3 / T 3 (vanligst L 17) | lik |
| 118 | E→G | trefold | 19,2 | 6,7 | 48,8 | T122 (ingen) | E 6 / G 1 (vanligst S 9) | FTN-2 |
| 119 | Q→N | trefold | 21,5 | 7,8 | 51,2 | D123 (ingen) | Q 5 / N 1 (vanligst D 11) | FTN-2 |
| 120 | R→H | trefold | 22,4 | 10,1 | 53,0 | K124 (ingen) | R 1 / H 15 (vanligst H 15) | FTN-1 |
| 127 | N→D | trefold | 15,4 | 2,9 | 40,1 | D131 (= FTN-2) | N 4 / D 29 (vanligst D 29) | FTN-1 |
| 128 | Y→F | bro | 11,5 | 7,1 | 38,5 | F132 (= FTN-2) | Y 2 / F 30 (vanligst F 30) | FTN-1 |
| 130 | Q→E | trefold | 13,0 | 2,9 | 36,5 | E134 (= FTN-2) | Q 1 / E 28 (vanligst E 28) | FTN-1 |
| 135 | E→D | bro | 10,4 | 9,5 | 30,1 | N139 (ingen) | E 9 / D 5 (vanligst E 9) | FTN-2 |
| 139 | H→K | bro | 11,0 | 11,3 | 25,0 | usikker tilordning | H 1 / K 12 (vanligst E 19) | FTN-1 |
| 147 | Y→M | distal | 14,4 | 25,4 | 16,5 | usikker tilordning | Y 8 / M 2 (vanligst H 13) | FTN-2 |
| 148 | I→V | distal | 17,6 | 29,5 | 17,2 | usikker tilordning | I 15 / V 15 (vanligst I 15) | lik |
| 151 | I→L | distal | 20,2 | 32,8 | 12,9 | usikker tilordning | I 3 / L 34 (vanligst L 34) | FTN-1 |
| 154 | A→V | firefold | 26,5 | 36,1 | 7,5 | usikker tilordning | A 3 / V 16 (vanligst V 16) | FTN-1 |
| 158 | L→V | firefold | 30,7 | 39,6 | 3,7 | L165 (= FTN-1) | L 19 / V 2 (vanligst L 19) | FTN-2 |
| 162 | L→V | firefold | 26,9 | 33,7 | 3,6 | L169 (= FTN-1) | L 19 / V 1 (vanligst L 19) | FTN-2 |
| 167 | E→H | firefold | 19,6 | 25,9 | 9,4 | usikker tilordning | E 1 / H 1 (vanligst L 11) | lik |

## Vedlegg B. Delanalysene og hvordan de er brukt

Tre delanalyser ble skrevet av egne underagenter mens notatet ble laget. Ingen av dem er ført inn uten redigering. De er lagt ved i `underlag/` slik at hvert tall og hvert forslag kan etterprøves. **Innholdet er delanalysenes egne resultater, ikke dette notatets**, bortsett fra det som står som kontrollert under. Interne betegnelser og lokale filstier er fjernet, og det er lagt inn en topptekst som sier hva filene er. Bare det som er nødvendig for å lese dem, er endret.

Tabell B1 viser hva hver delanalyse inneholder, hva jeg selv har kontrollert og hva som ikke er gjentatt.

**Tabell B1.** Delanalysene.

| Fil | Tema | Brukt i | Kontrollert av meg | Rettelser etter at jeg leste dem |
|---|---|---|---|---|
| `underlag/spor-a-asn106.md` | Asn106: strukturell rekognosering, roller N1–N7, MD-kampanje, forslag A1–A12, beslutningsmatrise, porter K1–K6, varianter og prediksjoner PA0–PA16 | Spor A (kapittel 6) og porter (kapittel 5) | Fe–Asn106-avstander (7URH, 8CU8, 7USN), radiell geometri, kjedekopier i 8CU8, vann ved ND2-posisjonen i 3AJO og 7A6A | 8CU8: kjedene er identiske kopier bare rundt Asn106, Fe og Cα, ikke ved trefold-ringen. Forbehold om vann i ND2-posisjonen etter 7A6A (bekreftet av meg) |
| `underlag/spor-b-kanaler.md` | Kanaler, dynamikk og protonering: ringmål, PROPKA, forslag B1–B15, porter G0–G3, blokker og prediksjoner P1–P6, antall PDB-oppføringer | Spor B (kapittel 6) og porter (kapittel 5) | PROPKA-medianene for Glu131 (leste utdatafilene). Ringmålene er ikke gjentatt | Påstanden om åtte «uavhengige» trefoldskanaler i 8CU8 er modelleringsvariasjon og ikke uavhengige målinger (§2.1) |
| `underlag/spor-c-eksperimenter.md` | Forsøk C0–C12 med beslutningsmatrise, og litteraturkontroll (23 påstander) | Spor C (kapittel 6) og litteraturkontroll (kapittel 7) | De tre avvikene fra rapporten (Bugg 2026b, Levi 1996 og Bou-Abdallah 2003) ved eget søk | Årstall for Zn/Tb-artikkelen (2003, ikke 2008). Merknaden om at ingen kilde er åpnet i fulltekst er beholdt |

**Poeng og sammenslåinger.** Delanalysene poengsatte etter samme skala (§3.1). Jeg har beholdt deres delskårer, med disse unntakene: A1 og B13 er slått sammen (R 6), A3 går inn i D2, D4 inn i A2, A11 og C3 er slått sammen (D 3 · M 5 · R 3 · T 5, V 7), A12 og C9 er slått sammen (D 2 · M 3 · R 2 · T 5, V 5), og C8 er senket fra R 4 til R 3 etter litteraturkontrollen. Kortene i kapittel 6 og tabellen i kapittel 4 er kontrollert mot hverandre med et skript.

**Data og skript.** `underlag/data/` har listene over HuHF-lignende og andre ferritinoppføringer i PDB (delanalyse B, k-mer-filter, ikke validert), ringmålene per struktur og PROPKA-medianene per kjede. `underlag/skript/` har skriptene delanalysene brukte. De er ikke gjennomgått linje for linje. Kjør dem i en tom mappe, med `python -I` og filstier som argumenter, og se dem som dokumentasjon.

## Vedlegg C. Filer i repoet og reproduksjon

Tabell C1 lister filene som følger med denne committen.

**Tabell C1.** Filer lagt til i denne committen.

| Sti | Innhold |
|---|---|
| `forskningsretninger.md` | Dette notatet |
| `strukturoppslag/README.md` | Datagrunnlag, miljø, skripttabell, reproduksjonskommandoer og begrensninger |
| `strukturoppslag/requirements.txt` | gemmi 0.7.5, numpy 2.5.5, scipy 1.18.1 og biopython 1.89 |
| `strukturoppslag/skript/` | Skriptene bak kapittel 2 og vedlegg A |
| `strukturoppslag/resultater/` | Utdata fra skriptene, inkludert kontrollsummer for inndata (`inndata_sha256.txt`) |
| `underlag/` | Delanalysene A, B og C med data og skript, og en README med begrepskart (vedlegg B) |
| `poengtabell/README.md` | Kolonner, skalaer og kommandoer |
| `poengtabell/forslag.tsv` | D, M, R, T og V for alle 53 forslag, med fase og avhengigheter |
| `poengtabell/lag_oversikt.py` | Regner G og P og lager oversiktstabellen i kapittel 4 |
| `poengtabell/sjekk_kort.py` | Sjekker at poengene i kortene i kapittel 6 stemmer med `forslag.tsv` |

**Reproduksjon av kapittel 2.** Strukturene hentes fra et PDB-speil med datostempel 1. januar 2026, og kommandoene står i `strukturoppslag/README.md`. Nedlastede filer er data og ikke kode: legg dem i en egen mappe, kjør skriptene fra en annen mappe, og kjør Python med `-I`. En ny kjøring ga identiske tabeller (justering og konservering), men dette er ikke prøvd på en annen maskin.

**Poengtabellen i kapittel 4** lages fra `poengtabell/forslag.tsv`. Gjennomsnitt (G) og prioritet (P) regnes ut og rangeres av `lag_oversikt.py`, og `sjekk_kort.py` kontrollerer at poengene i kortene i kapittel 6 stemmer med filen. Skal poengene endres, rettes de i `forslag.tsv`, tabellen lages på nytt, og kortene rettes etter sjekken.

```bash
python3 -I poengtabell/lag_oversikt.py oversikt.md poengtabell/forslag.tsv
python3 -I poengtabell/sjekk_kort.py poengtabell/forslag.tsv forskningsretninger.md
```

