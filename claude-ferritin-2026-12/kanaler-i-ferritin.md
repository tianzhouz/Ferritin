# Kanaler i ferritin: trefolds- og firefoldskanalene i FTN-1 og FTN-2 fra *Caenorhabditis elegans* sammenlignet med humant H-ferritin og andre ferritiner

*Fagrapport, 17. desember 2026*

## Sammendrag

FTN-2 fra *Caenorhabditis elegans* oksiderer Fe²⁺ omtrent ti ganger raskere enn FTN-1, selv om ferroksidaseligandene er identiske. Rapporten undersøker om strukturen i ferritinets trefolds- og firefoldskanaler kan forklare forskjellen. Den bygger på prosjektets statiske geometri- og kontinuumelektrostatikkberegninger, motivsøk i 15 deponerte 24-merer og 43 predikerte Mucorales-monomerer og publiserte kinetikkdata.

I trefoldskanalen har FTN-1 Glu118, Asn127 og Gln130 der FTN-2 har Gly118, Asp127 og Glu130 (HuHF 122, 131 og 134). Inngangen er tydelig bredere i FTN-2. Forskjellen i flaskehalsradius (0,61 mot 0,90 Å) er derimot ikke større enn variasjonen mellom to modeller av samme protein. Hvilket protein som har det mest negative kanalpotensialet, avhenger av protoneringsmodellen. Det langsomme FTN-1 har mer negativt potensial enn det raske HuHF under alle åtte betingelser. I firefoldskanalen gir Leu158/Leu162 i FTN-1 en trangere pore enn Val158/Val162 i FTN-2 (0,67 mot 1,16 Å), med samme polaritet. Ingen struktur viser en sammenhengende kjede av ordnede vannmolekyler.

Kanalmotivene er delvis overførbare: posisjonene lar seg tilordne i fjernt beslektede ferritiner, men restene varierer. Mucorales-sekvensene faller i to foreløpige grupper, M1 og M2, som holdes atskilt fra de upubliserte kladene I og II. Alle publiserte kinetikkdata gjelder ferroksidasjon eller aktivitet, ikke direkte målt ionetransport, og betingelsene varierer mellom studiene. De statiske beregningene forklarer ikke den omtrent tidoble forskjellen i ferroksidasjonshastighet. Dynamiske beregninger, pKₐ-beregninger med kobling og forsøk med kanalvarianter under identiske betingelser gjenstår.

**Nøkkelord:** ferritin, trefoldskanal, firefoldskanal, *C. elegans*, FTN-1, FTN-2, Poisson–Boltzmann-elektrostatikk, kanalmotiv, ferroksidasjon, Mucorales

**Grunnlag og avgrensning.** Rapporten bygger på fem prosjektdokumenter: hovedrapporten «Ionekanaler i ferritin» (versjon 2) og delanalysene P0 (korrigert elektrostatikk for trefoldskanalen), P1 (ekstern geometrikontroll og ny kjøring fra tom mappe), P2 (firefoldskanalen) og P3 (motivsøk på tvers av ferritiner og sammenstilling av motiv, poreåpning og hastighet). Resultatverdiene er hentet fra disse dokumentene. Unntakene er hydropativerdiene fra Kyte og Doolittle (1982) og opplysningene fra litteraturen. Det er ikke gjort nye struktur- eller elektrostatikkberegninger. Der rapporten regner ut differanser, forhold, spenn eller ladningssummer fra rapporterte verdier, er tallene merket «avledet». Referansene ble kontrollert ved sluttkontrollen, og opplysningene som da ble lagt til fra kildenes sammendrag, er listet i vedlegg A. Merknaden «referansekontroll» i teksten viser til denne kontrollen. Filstier og figurnavn viser til prosjektets arbeidsmappe, som ikke ligger i dette repoet. Vedlegg A gir en oversikt over de viktigste filene.

## 1 Innledning

Ferritin lagrer jern som et ferrimineral inne i et hult proteinskall av 24 underenheter med oktaedrisk symmetri. Skallet har åtte kanaler langs trefoldsaksene og seks langs firefoldsaksene. I underenheter av H-typen oksideres Fe²⁺ til Fe³⁺ i et ferroksidasesenter. Litteraturen i materialet knytter innpassasjen av Fe²⁺ særlig til trefoldskanalene (Takahashi og Kuyucak 2003; Behera og Theil 2014; Chandramouli et al. 2016). Firefoldskanalenes funksjon er lite belyst i det samme materialet.

Rundormen *C. elegans* har to ferritiner, FTN-1 og FTN-2. Ved 48 Fe²⁺ per proteinskall oksiderer FTN-2 Fe²⁺ omtrent ti ganger raskere enn FTN-1 og med tilsvarende hastighet som humant H-kjedeferritin (HuHF), selv om ferroksidaseligandene i de to rundormproteinene er identiske (Mubarak et al. 2023). Forfatterne foreslo at en bredere inngang og en mer markert ladningsgradient i trefoldskanalen fremmer raskere innpassasje av Fe²⁺ i FTN-2. Rapporten undersøker i hvilken grad strukturelle og elektrostatiske egenskaper ved kanalene kan forklare denne forskjellen.

Ni analysepunkter gjennomgås først for trefoldskanalen (del I) og deretter for firefoldskanalen (del II):

1. rester som litteraturen knytter til porestrukturen
2. radiusprofiler, flaskehalsradier og porevolum i FTN-1 og FTN-2
3. rester, ladninger og potensial langs poreaksen, med FTN-2 som utgangspunkt
4. sammenligning av de relevante restene i FTN-1 og FTN-2 ved sekvensjustering
5. definisjon av kanalmotivet
6. kartlegging av motivet på HuHF-strukturen, med tilbakekobling til punkt 5 og atskillelse av kalibrering og uavhengig test
7. sammenhengen mellom motiv og porestørrelse
8. overførbarhet til andre homooligomere ferritiner, inkludert Mucorales
9. publiserte kinetikkdata med forsøksbetingelser, med skille mellom ferroksidasjon og direkte målt ionetransport

Del III sammenstiller funnene, drøfter hvorfor de statiske beregningene ikke forklarer hastighetsforskjellen og samler det gjenstående arbeidet. Hvert analysepunkt avsluttes med en kort angivelse av hva som gjenstår.

## 2 Materiale og metoder

### 2.1 Evidensnivåer

Utsagn i resultatdelene er merket etter grunnlag (tabell 1). For hver litteraturkilde er det angitt om fulltekst eller bare sammendrag er gjennomgått (tabell 2).

**Tabell 1.** Merking av evidensnivå.

| Merke | Betydning |
|---|---|
| **[Forsøk]** | Eksperimentelle data: publiserte målinger eller deponerte strukturmodeller |
| **[Beregning]** | Beregning utført i prosjektet |
| **[Litteraturberegning]** | Beregning eller simulering publisert av andre |
| **[Hypotese]** | Forklaring som ikke er testet |
| **[Uavklart]** | Åpent spørsmål eller uoverensstemmelse i grunnlaget |

### 2.2 Litteraturgrunnlag

**Tabell 2.** Litteratur som inngår i analysen.

| Kilde | Resultat som brukes | Materiale gjennomgått |
|---|---|---|
| Mubarak et al. 2023 | Strukturer og ferroksidasjonskinetikk for FTN-1 og FTN-2 | Fulltekst fra forfatterarkiv, uten tilleggsmateriale |
| Bugg et al. 2026a (*Dalton Trans.*) | Hastighetskonstanter for HuHF og humant mitokondrieferritin; HuHF D131N mister den raske oksidasjonsfasen, og effekten er mindre i mitokondrieferritin | Fulltekst, uten figurer og tilleggsmateriale |
| Bugg et al. 2026b (*Angew. Chem.*) | HuHF E61A svekker overføringen av Fe³⁺ fra ferroksidasesenteret og mineraliseringen | Sammendrag |
| Levi et al. 1996 | Substitusjoner ved D131/E134 i HuHF halverer omtrent ferroksidaseaktiviteten og jernopptaket; substitusjoner av His118 og Cys130 reduserer terbiumbinding og jerninkorporering | Sammendrag |
| Behera og Theil 2014 | Karboksylater mellom kanalutløpet og ferroksidasesenteret er nødvendige for aktivitet | Sammendrag |
| Takahashi og Kuyucak 2003 | Elektrostatiske forhold fremmer passasje av Fe²⁺ gjennom trefoldskanalen; firefoldskanalen foreslås å være en protonkjede | Sammendrag |
| Chandramouli et al. 2016 | Molekyldynamikk, setespesifikk mutagenese og kinetikk for Fe²⁺-translokasjon i froskeferritin | Sammendrag |
| Chandramouli et al. 2019 | Beregninger av ionetransitt gjennom trefoldskanalen i froskeferritin | Sammendrag |

Evidensgrunnlaget for de enkelte litteraturpåstandene er registrert i `data/literature/literature_evidence.csv`. Ved sluttkontrollen ble sammendragene for kildene kontrollert på nytt, og enkelte opplysninger ble lagt til (vedlegg A).

### 2.3 Strukturer og nummerering

**Tabell 3.** Hovedstrukturer.

| PDB | Protein | Metode og oppløsning | pH | Merknader |
|---|---|---|---|---|
| 3AJO | HuHF | Røntgendiffraksjon, 1,52 Å | 9,0 | 2 M MgCl₂; referansekoordinatsystem |
| 7A6A | HuHF K86Q | Kryo-EM, 1,15 Å | 7,6 | Replikat for HuHF |
| 7USN | FTN-1 | Røntgendiffraksjon, 1,79 Å | 5,0 | Ammoniumsulfat; eneste FTN-1-struktur i analysen |
| 7URH | FTN-2 | Røntgendiffraksjon, 1,47 Å (artikkel: 1,44 Å) | 6,6 (artikkel) | Fe modellert |
| 8CU8 | FTN-2 | Kryo-EM, 1,91 Å (artikkel: 1,89 Å) | 8,0 (PDB-oppføring) | Replikat for FTN-2 |

**[Beregning]** Alle fem modellene er 24-merer med oktaedrisk symmetri. For rundormens krystallstrukturer er Cα-RMSD mot 3AJO 0,62–0,76 Å. Sekvensidentiteten med HuHF er 55 % for FTN-1 og 61 % for FTN-2.

Rester angis med *C. elegans*-nummerering når ikke annet er oppgitt. HuHF-nummeret er 4 høyere ved trefoldsposisjonene og 7 høyere ved firefoldsposisjonene, slik at for eksempel Asp127 i FTN-2 svarer til Asp131 i HuHF, og Glu166 i FTN svarer til His173 i HuHF. Krystallene ble dyrket ved ulik pH og i ulike medier, noe som kan påvirke sidekjedenes konformasjoner. Artssammenligningen omfatter i tillegg tolv andre deponerte 24-merer (avsnitt I.7, I.8 og II.8).

### 2.4 Kanalgeometri

Kanalradius ble bestemt som radien til den største kulen som får plass i hvert plan vinkelrett på kanalaksen, med faste van der Waals-radier. Flaskehalsradius er minimumet langs aksen. Metoden ble kontrollert med et tredimensjonalt søk etter bredeste vei, med syntetiske geometrier og med CAVER 3.0.3 (Chovancova et al. 2012). CAVER ble kjørt på kanal 1 i hver struktur, bare for trefoldskanalen, med sonderadius 0,4 Å, skallradius 8 Å og skalldybde 2 Å. HOLE ble ikke kjørt fordi en Windows-versjon manglet i arbeidsmiljøet. En endring av alle atomradier med ±10 % endrer flaskehalsradius i trefoldskanalen med omtrent ±0,17 Å.

Hovedverdiene for trefoldskanalen er gjennomsnitt over flere symmetrirelaterte kanaler. Hovedverdiene for firefoldskanalen er gjennomsnitt over de seks kanalene innenfor det faste intervallet z = 36,75–57,25 Å, som dekker den innsnevrede delen av HuHF-kanalen. Symmetrirelaterte kanaler er kopier fra samme modell og utgjør derfor ett strukturelt datagrunnlag, ikke uavhengige replikater. Alle radier gjelder én statisk modell, og atomene behandles som harde kuler. Som referanse for et vannmolekyl brukes en radius på om lag 1,4 Å.

### 2.5 Elektrostatikk

Ladninger og radier ble tilordnet med PDB2PQR og PARSE-parametre (Dolinsky et al. 2004; Sitkoff et al. 1994), og potensialet ble løst med APBS (Jurrus et al. 2018) for hele 24-meren. Beregningene brukte linearisert Poisson–Boltzmann-ligning, dielektrisk konstant 4 i proteinet, ionestyrke 0,15 M og 298,15 K. Metallioner ble fjernet. Forsøkene det sammenlignes med, ble utført ved 20 °C (Mubarak et al. 2023) og 25 °C (Bugg et al. 2026a).

Amidorienteringene i de deponerte strukturene ble beholdt ved at hydrogenbindingsoptimaliseringen i PDB2PQR ble slått av (`--noopt`). Standardoptimaliseringen snudde Gln130 i FTN-1, slik at referanseberegningen for FTN-1 i første versjon av analysen brukte en mindre plausibel orientering (avsnitt I.3).

Protoneringstilstandene ble satt på to måter: med pKₐ fra modellforbindelser og med PROPKA (Olsson et al. 2011). Beregningene ble gjort ved pH 6,2, som tilsvarer forsøksbetingelsene hos Mubarak et al. (2023), og ved pH 7,0. Alle His-rester ble satt manuelt til enten nøytral tilstand eller ladning +1. Med pKₐ fra modellforbindelser er det bare His som avhenger av pH i kanalintervallet, og fordi His-tilstanden ble satt manuelt, er disse resultatene identiske ved pH 6,2 og 7,0. Kombinasjonene gir til sammen åtte betingelser.

For firefoldskanalen ble det samme oppsettet brukt med aksen rotert til en firefoldsakse. Hovedresultatene for firefoldskanalen gjelder pKₐ fra modellforbindelser, pH 6,2 og nøytral His.

Løseren ble kontrollert mot Coulomb- og Debye–Hückel-løsningene for en punktladning, med avvik innenfor 5 %. Randbetingelsene sdh og mdh i APBS ga 0,02 mV forskjell. Kontrollene validerer den numeriske løsningen, ikke proteinmodellen. Figurene `fig06`–`fig08` bygger på det opprinnelige oppsettet (pH 7,0 og standard amidoptimalisering). De er beholdt for å vise bidrag fra enkeltrester, effekter av substitusjoner og snitt gjennom kanalen.

### 2.6 Motiver og artssammenligning

Motivene angis som strenger med én bokstav per posisjon i HuHF-nummerering: 118, 122, 131, 134 og 135 i trefoldskanalen, 165, 169 og 173 i firefoldskanalen og 27, 34, 61, 62, 65, 107 og 141 i ferroksidasesenteret. Tegnet `-` betyr at posisjonen ikke ble identifisert. Variable posisjoner skrives med hakeparentes, for eksempel `[S/A/G/K]`.

Strukturene ble superponert på HuHF, og hver motivposisjon ble tilordnet romlig og kontrollert mot sekvensjustering. Prosedyren for firefoldsmotivet er dokumentert i detalj (avsnitt II.5). Artssammenligningen omfatter 15 eksperimentelt bestemte 24-merer, med én kanal av hver type per struktur. Den romlige tilordningen er usikker når Cα-RMSD for hovedkjeden mot HuHF overstiger omtrent 2,5 Å.

Mucorales-sekvensene ble hentet fra UniProt (UniProt Consortium 2025) som oppføringer med Pfam-domenet PF00210. Av 58 oppføringer ble 49 sekvenser med 140–260 rester beholdt, og AlphaFold DB (Jumper et al. 2021; Varadi et al. 2024) hadde modeller for 43 av dem. Modellene ble tilpasset HuHF-24-meren én kjede om gangen, uten konformasjonsendringer. Sekvensene ble gruppert med gjennomsnittlig kobling basert på parvis sekvensidentitet, og treet ble inspisert før det ble delt i seks klynger.

### 2.7 Validering og reproduserbarhet

- Alle 13 automatiserte tester bestod.
- Sekvensjustering og strukturell superponering ga samme tilordning ved alle sammenlignede trefolds- og firefoldsposisjoner i hovedproteinene.
- Hele arbeidsflyten ble kjørt på nytt fra en tom mappe, med ny nedlasting av alle inngangsstrukturer og sekvenser. Alle trinn hadde avslutningskode 0, og kjøringen tok omtrent 3,5 timer. Av 282 sammenlignede data- og resultatfiler var 281 byte for byte identiske med arbeidsprosjektet (antallet 282 er avledet). Den avvikende filen var `caver_profiles.csv`: profilen for 3AJO hadde 725 i stedet for 726 punkter, med største avvik 0,13 Å ved z ≈ 43 Å, utenfor flaskehalsen. Flaskehalsradiene fra CAVER var identiske. Årsaken ble ikke fastslått, selv om CAVER kjøres med fast startfrø.
- Tre filer lages utenfor arbeidsflyten: `results/kinetics/kinetics_evidence.csv`, som er manuelt sammenstilt fra litteraturen, og `results/electrostatics/validation/3AJO_baseline_boundary_{mdh,sdh}.csv`, som stammer fra en separat kontroll av randbetingelsene.
- Figurer og logger inngikk ikke i sammenligningen, og installasjon fra `environment.yml` ble ikke testet.
- Tre tidligere avvik ble rettet: en manglende resultatmappe stoppet første kjøring fra tom mappe, uten at testene fanget opp feilen. Rekkefølgen på atomnavn i `bottleneck_contacts` varierte mellom kjøringer. To sammendragsfiler var ikke regenerert etter P0.

## Del I – Trefoldskanalen

### I.1 Rester som litteraturen knytter til porestrukturen

Litteraturen i materialet peker på tre grupper av rester (tabell 4).

**Karboksylatparet Asp131/Glu134 i HuHF.** **[Forsøk]** Levi et al. (1996) beskriver Asp131 og Glu134 som restene som kler den trangeste delen av trefoldskanalen. Substitusjoner av disse restene halverte omtrent både ferroksidaseaktiviteten og jernopptaket fra Fe(II)-løsning (sammendrag). Sammendraget angir ikke hvilke rester som ble satt inn. I prosjektets kinetikktabell er varianten registrert som D131A/E134A. **[Forsøk]** Substitusjonen D131N fjerner én karboksylatgruppe i kanalen og eliminerer den raske oksidasjonsfasen (Bugg et al. 2026a). Dette er det tydeligste eksperimentelle holdepunktet i materialet for at kjemien i kanalen påvirker ferroksidasjonskinetikken.

**His118 og Cys130 i HuHF.** **[Forsøk]** Ifølge sammendraget til Levi et al. (1996) reduserte substitusjoner av His118 og Cys130, som også vender mot kanalen, terbiumbindingen og jerninkorporeringen fra Fe(III)-citrat. Forfatterne konkluderer med at trefoldskanalene er hovedveien for jern inn i hulrommet i H- og L-ferritiner, og at minst to metallbindingsseter i kanalen deltar (referansekontroll). Cys130 inngår ikke i prosjektets motiv.

**Restene som skiller rundormproteinene.** **[Forsøk]** Mubarak et al. (2023) rapporterte strukturer og kinetikk for FTN-1 og FTN-2. **[Hypotese]** Forfatterne foreslår at en bredere inngang og en mer markert ladningsgradient gjennom kanalen fremmer raskere innpassasje av Fe²⁺ i FTN-2. **[Beregning]** I prosjektets strukturdata svarer dette til Gly118 i FTN-2 mot Glu118 i FTN-1 ved inngangen (HuHF 122) og Asp127/Glu130 i FTN-2 mot Asn127/Gln130 i FTN-1 i innsnevringen (HuHF 131/134). **[Forsøk]** Varianten FTN-2 N106V følger villtypen ved 2 s og avviker etter 10 s (Mubarak et al. 2023). Forfatterne foreslår at Asn106 deltar i transporten av jern fra ferroksidasesenteret til hulrommet (sammendrag, referansekontroll). **[Beregning]** Asn106 ligger 18–20 Å fra trefoldsaksen, utenfor kanalveggen, og regnes derfor ikke som en porerest.

**Karboksylater mellom kanalutløpet og ferroksidasesenteret.** **[Forsøk]** I froskeferritin er bevarte karboksylater på skallets indre overflate nødvendige for aktivitet, og substitusjonene E57A og E136A gir lavere aktivitet (Behera og Theil 2014, sammendrag). Ifølge sammendraget ga variantene mindre dannelse og nedbrytning av det diferriske peroksomellomproduktet og mindre mineralakkumulering, og de krevde høyere Fe²⁺-konsentrasjon for metning. E57 og E136 ligger mellom kanalkarboksylatene D127/E130 og enzymsetene (referansekontroll). Disse restene ligger utenfor selve poren, men på veien fra kanalutløpet til det katalytiske setet.

**[Litteraturberegning]** Elektrostatiske beregninger tilsier at trefoldskanalen er veien for Fe²⁺. Enverdige ioner kan også passere, men toverdige ioner i poren hemmer dette, en seleksjonsmekanisme som minner om kalsiumkanaler (Takahashi og Kuyucak 2003, sammendrag). Beregninger av ionetransitt i froskeferritin tilsier at ledning av Fe²⁺ krever to Fe²⁺-ioner i kanalen. E130 kan ifølge de samme beregningene virke som selektivitetsport for metallioner (Chandramouli et al. 2019, sammendrag, referansekontroll). Ut fra nummereringen tilsvarer E130 HuHF Glu134 og FTN-posisjon 130 (avledet). **[Litteraturberegning og forsøk]** Chandramouli et al. (2016) kombinerte molekyldynamikk, setespesifikk mutagenese og kinetiske målinger i froskeferritin. De beskriver translokasjonen som en dynamisk prosess med flere ioner og trefoldskanalen som den eneste jerngjennomtrengelige kanalen i virveldyrferritiner (sammendrag).

**Tabell 4.** Trefoldsposisjoner og litteraturgrunnlaget for dem.

| HuHF-posisjon | FTN-posisjon | HuHF | FTN-1 | FTN-2 | Grunnlag i materialet |
|---|---|---|---|---|---|
| 118 | 114 | His | His | His | Levi et al. 1996 (His118-substitusjon; sammendrag) |
| 122 (inngang) | 118 | Thr | Glu | Gly | Inngangens bredde; forfatternes hypotese (Mubarak et al. 2023) |
| 131 | 127 | Asp | Asn | Asp | Levi et al. 1996; Bugg et al. 2026a (D131N); Mubarak et al. 2023 |
| 134 | 130 | Glu | Gln | Glu | Levi et al. 1996; Mubarak et al. 2023; Chandramouli et al. 2019 (E130 som mulig selektivitetsport) |
| 135 | 131 | Thr | Glu | Glu | Motivposisjon; Glu131 inngår i flaskehalsen i FTN-1 |

Prosjektets trefoldsmotiv omfatter alle fem posisjonene. Litteraturen gir funksjonsdata for posisjon 118, 131 og 134, og posisjon 122 inngår i forfatternes forklaring for rundormparet. For posisjon 135 dokumenterer materialet bare den strukturelle plasseringen.

**Gjenstår.** Fulltekstene til Levi et al. (1996) og Behera og Theil (2014) bør gjennomgås for å fastslå substitusjoner, betingelser og effektstørrelser. Det samme gjelder Takahashi og Kuyucak (2003) og Chandramouli et al. (2016, 2019). Eventuelle funksjonsdata for posisjon 135 er ikke kartlagt.

### I.2 Radiusprofiler, flaskehalsradier og porevolum

**Tabell 5.** Geometri i trefoldskanalen. Verdiene er gjennomsnitt over symmetrirelaterte kanaler.

| Struktur | Flaskehalsradius (Å) | Radius langs bredeste vei (Å) | Innskrevet volum (Å³) | Rester ved flaskehalsen |
|---|---|---|---|---|
| HuHF 3AJO | 0,97 | 0,97 | 509 | Glu134 (HuHF) |
| HuHF 7A6A | 0,64 | 0,57 | 416 | Glu134 (HuHF) |
| FTN-1 7USN | 0,61 | 0,45 | 318 | Glu131 eller Asn127 |
| FTN-2 7URH | 0,90 | 0,86 | 737 | Glu130 |
| FTN-2 8CU8 | 1,21 | 1,12 | 788 | Glu130, Asp127 |

**Inngangen.** **[Beregning]** Ved inngangen når Glu118 i FTN-1 inn til 3,3 Å fra aksen, mens Gly118 i FTN-2 ligger 6,9 Å unna. Gjennomsnittlig radius i den ytre delen av kanalen er 2,5 Å i FTN-1, 4,4 Å i FTN-2 og 3,0 Å i HuHF. Forskjellene mellom FTN-1 og FTN-2 er 3,6 Å i minste avstand til aksen og 1,9 Å i gjennomsnittsradius (avledet). Begge er langt større enn følsomheten for atomradiene og variasjonen mellom modeller av samme protein. Forskjellen ved inngangen støttes av begge FTN-2-modellene og den ene FTN-1-modellen.

**Flaskehalsen.** **[Beregning]** FTN-1 har den trangeste flaskehalsen (0,61 Å), mens FTN-2 har 0,90 Å i 7URH og 1,21 Å i 8CU8. Forskjellen mellom FTN-2 (7URH) og FTN-1 er 0,29 Å. Til sammenligning er forskjellen 0,31 Å mellom de to FTN-2-modellene og 0,33 Å mellom de to HuHF-modellene (avledet). Forskjellen mellom proteinene er altså ikke større enn forskjellen mellom to modeller av samme protein, og støtten for en reell forskjell i flaskehalsradius er svak. Modellene skiller seg i metode, pH og krystallisasjonsmedium (tabell 3), og FTN-1 er representert ved én krystallform. I alle modellene er radius langs bredeste vei lik eller litt mindre enn flaskehalsradien fra plananalysen. Det er forenlig med at en gjennomgående vei må passere hvert plan. Avstanden mellom de to målene er størst i FTN-1 (0,16 Å; avledet).

**Porevolum.** **[Beregning]** Det innskrevne volumet er 318 Å³ i FTN-1, 737–788 Å³ i FTN-2 og 416–509 Å³ i HuHF. Volumet i FTN-2 er dermed 2,3–2,5 ganger større enn i FTN-1 (avledet). Dette er forenlig med den bredere ytre delen av kanalen i FTN-2.

**Ekstern kontroll med CAVER.** Tabell 6 sammenligner CAVER 3.0.3 med prosjektets metode for kanal 1 i hver struktur.

**Tabell 6.** Flaskehalsradius i kanal 1 målt med CAVER og prosjektets egen metode.

| PDB | Protein | CAVER (Å) | Egen metode (Å) | z ved flaskehalsen, CAVER (Å) | RMSD i kjerneregionen (Å) | Gjennomsnittlig avvik, CAVER − egen metode (Å) |
|---|---|---|---|---|---|---|
| 3AJO | HuHF | 1,10 | 0,97 | 51,1 | 0,14 | +0,13 |
| 7USN | FTN-1 | 0,50 | 0,59 | 45,4 | 0,17 | +0,12 |
| 7URH | FTN-2 | 1,04 | 0,91 | 51,5 | 0,13 | +0,13 |
| 8CU8 | FTN-2 (kryo-EM) | 1,37 | 1,24 | 52,7 | 0,15 | +0,15 |

**[Beregning]** Profilene har RMSD på 0,13–0,17 Å, og CAVER gir i gjennomsnitt 0,12–0,15 Å større radier. Ved selve flaskehalsen i FTN-1 gir CAVER likevel en mindre verdi enn prosjektets metode (0,50 mot 0,59 Å). Rangeringen er den samme med begge metodene: FTN-1 < FTN-2 (7URH) < HuHF (3AJO) < FTN-2 (8CU8). Begge metodene behandler atomene som harde kuler i én statisk modell, så sammenligningen kontrollerer målemetoden og ikke den strukturelle usikkerheten. Verdiene for kanal 1 avviker med opptil 0,03 Å fra gjennomsnittene over flere kanaler (0,59 mot 0,61 Å for 7USN, 0,91 mot 0,90 Å for 7URH og 1,24 mot 1,21 Å for 8CU8; avledet).

**Følsomhet og fysisk tolkning.** **[Beregning]** Når alle atomradier endres med ±10 %, endres flaskehalsradien med omtrent ±0,17 Å. Alle flaskehalsene er trangere enn et hydrert Fe²⁺-ion. **[Hypotese]** Passasje krever derfor sidekjedebevegelser, delvis dehydrering eller begge deler.

Profilene er vist i `fig01`, `fig09` og `fig10`. CAVER-resultatene ligger i `results/geometry/caver/caver_summary.csv` og `caver_profiles.csv`.

**Gjenstår.** Flere FTN-1-strukturer, for eksempel fra andre krystallformer, kryo-EM eller krystaller nær pH 6,2, trengs for å avgjøre om forskjellen i flaskehalsradius er reell. Radiusfordelinger fra molekyldynamikk kan vise hvor ofte kanalen åpner seg. HOLE eller MOLE kan brukes som en tredje metode.

### I.3 Rester, ladninger og potensial langs poreaksen

**FTN-2 som utgangspunkt.** **[Beregning]** Inngangen til trefoldskanalen i FTN-2 dannes av Gly118-ringen (HuHF 122). Denne ringen har ingen sidekjede og ligger 6,9 Å fra aksen. Innsnevringen dannes av Asp127- og Glu130-ringene (HuHF 131 og 134). Glu130 er flaskehalsresten i 7URH (z = 51,5 Å med CAVER), mens både Glu130 og Asp127 bidrar i 8CU8 (z = 52,7 Å). Posisjon 130 tilsvarer E130 i froskeferritin, som beregninger har pekt ut som en mulig selektivitetsport for metallioner (Chandramouli et al. 2019; referansekontroll). Motivet omfatter i tillegg His114 (HuHF 118) og Glu131 (HuHF 135). Materialet angir ikke hvor langs aksen disse to ringene ligger.

**FTN-1 sammenlignet med FTN-2.** **[Beregning]** FTN-1 har en ladet Glu118-ring ved inngangen og de nøytrale amidringene Asn127 og Gln130 i innsnevringen. Glu131 er felles for de to rundormproteinene. Flaskehalsen i FTN-1 dannes av Glu131 eller Asn127 og ligger ved z = 45,4 Å. Den ligger dermed 6–7 Å fra flaskehalsene i FTN-2 og HuHF (z = 51,1–52,7 Å) langs aksen (avledet).

**HuHF.** **[Beregning]** HuHF har Thr122 ved inngangen og Asp131/Glu134 i innsnevringen. Glu134 danner flaskehalsen i begge HuHF-modellene.

**Tabell 7.** Nettoladning (e) i de tre ringene ved HuHF-posisjon 122, 131 og 134. Hver ring består av tre symmetrirelaterte rester.

| Ring (HuHF-posisjon) | HuHF | FTN-1 | FTN-2 |
|---|---|---|---|
| 122 (inngang) | Thr 0 | Glu −3 | Gly 0 |
| 131 | Asp −3 (PROPKA 0) | Asn 0 | Asp −3 (PROPKA 0) |
| 134 | Glu −3 (PROPKA 0) | Gln 0 | Glu −3 (PROPKA 0) |
| Sum, pKₐ fra modellforbindelser (avledet) | −6 | −3 | −6 |
| Sum, PROPKA (avledet) | 0 | −3 | 0 |

I 8CU8 predikerer PROPKA at Glu130-ringen forblir ladet (−3). Ringen ved HuHF-posisjon 135, som er Glu131 i begge rundormproteinene, inngår ikke i tabellen.

**[Beregning]** Med pKₐ fra modellforbindelser har HuHF og FTN-2 −6 e i de tre ringene, mens FTN-1 har −3 e. PROPKA predikerer at Asp- og Glu-ringene ved posisjon 131 og 134 i HuHF og FTN-2 (7URH) er nøytrale. Da forsvinner ladningsforskjellen mellom FTN-1 og FTN-2 i innsnevringen, og FTN-1 får den største negative ladningen på grunn av Glu118. Protoneringen av de nærliggende karboksylatgruppene er derfor den største uavklarte faktoren i elektrostatikken. **[Hypotese]** Bundet Fe²⁺ forventes å favorisere den ioniserte formen. Dette ble ikke beregnet.

**Amidorienteringene i FTN-1.** Orienteringen av Asn127 og Gln130 bestemmer om amidets oksygen eller nitrogen vender mot aksen, og påvirker dermed potensialet. **[Beregning]** I den deponerte strukturen donerer Gln130 NE2 en hydrogenbinding til hovedkjedeoksygenet i Ala123 (2,85–2,95 Å). Dette gir god støtte for den deponerte orienteringen. For Asn127 er avstanden fra ND2 til Glu131 OE2 3,14 Å, med vinkelen CG–ND2···O 108° og oksygenet 0,9 Å utenfor amidplanet. Dette taler for den deponerte orienteringen, men støtten er bare moderat fordi både OD1 og ND2 har kontakt med vannmolekyler og har tilsvarende B-faktorer. Standardoptimaliseringen i PDB2PQR snudde Gln130, og referanseberegningen for FTN-1 i første versjon brukte derfor den mindre plausible orienteringen. Resultatene nedenfor bygger på de deponerte orienteringene.

**Tabell 8.** Gjennomsnittlig potensial langs aksen i kanalintervallet (mV).

| Protoneringsmodell | His | pH | HuHF | FTN-1 | FTN-2 |
|---|---|---|---|---|---|
| pKₐ fra modellforbindelser | Nøytral | 6,2 og 7,0 | −474 | −652 | −706 |
| pKₐ fra modellforbindelser | +1 | 6,2 og 7,0 | −164 | −348 | −487 |
| PROPKA | Nøytral | 6,2 | −44 | −397 | −242 |
| PROPKA | +1 | 6,2 | +266 | −92 | −21 |
| PROPKA | Nøytral | 7,0 | −44 | −627 | −261 |
| PROPKA | +1 | 7,0 | +266 | −322 | −40 |

P0 angir ikke eksplisitt hvilken FTN-2-modell potensialene gjelder.

- **[Beregning]** Rangeringen av rundormproteinene avhenger av protoneringsmodellen. Med pKₐ fra modellforbindelser har FTN-2 det mest negative kanalpotensialet, mens FTN-1 har det mest negative med PROPKA ved begge pH-verdiene.
- **[Beregning]** Under alle åtte betingelser har FTN-1 mer negativt gjennomsnittspotensial enn HuHF. FTN-1 er omtrent ti ganger langsommere enn FTN-2, mens HuHF og FTN-2 har tilsvarende hastighet. Det gjennomsnittlige kanalpotensialet følger derfor ikke de rapporterte ferroksidasjonshastighetene.
- **[Beregning]** Overgangen fra pKₐ fra modellforbindelser til PROPKA gjør gjennomsnittet 430 mV mindre negativt i HuHF, 464 mV mindre negativt i FTN-2 og 255 mV mindre negativt i FTN-1 (nøytral His, pH 6,2; avledet). Protonering av His gjør gjennomsnittet 219–310 mV mindre negativt, og effekten er minst i FTN-2 (avledet). Karboksylatenes protonering er dermed den største enkeltfaktoren.
- **[Beregning]** Med PROPKA blir FTN-1 230 mV mer negativ når pH øker fra 6,2 til 7,0. FTN-2 blir 19 mV mer negativ, mens HuHF er uendret (avledet). Fordi His-tilstanden ble satt manuelt, må endringen i FTN-1 skyldes én eller flere andre titrerbare grupper med PROPKA-pKₐ mellom 6,2 og 7,0. Materialet identifiserer ikke disse gruppene.
- **[Beregning]** Potensialer på flere hundre millivolt og opp mot voltområdet ligger utenfor området der en kontinuummodell med faste ladninger gir meningsfulle energier. Uttrykket 2eφ bør derfor ikke tolkes som bindingsenergi eller energibarriere. Som illustrasjon svarer −706 mV til 2eφ ≈ −136 kJ mol⁻¹ (avledet).
- **[Beregning]** I det opprinnelige oppsettet ga Asp/Glu → Asn/Gln uten strukturell relaksasjon mindre negativt potensial, mens de omvendte substitusjonene ga mer negativt potensial. Bare retningen på endringen er vurdert.

Korrigerte potensialkurver er vist i `fig11`, og punktverdiene ligger i `results/electrostatics/profiles/*__p0_*`. Figurene `fig02`–`fig04` gjelder pH 6,2 og nøytral His.

**Gjenstår.** Protoneringen av karboksylatringene bør beregnes med kobling mellom nærliggende grupper og med Fe²⁺ til stede, for eksempel med konstant-pH-molekyldynamikk. Andre mangler er en dekomposisjon per rest i det korrigerte oppsettet, potensialprofiler med restposisjoner langs aksen og en egen tabell for 8CU8. Det gjenstår også å identifisere gruppene som gir pH-følsomheten i FTN-1 og å undersøke tettheten rundt Asn127 og Gln130 i 7USN.

### I.4 Sekvensjustering av de relevante restene

**Tabell 9.** Trefoldsposisjonene i FTN-1 og FTN-2 etter sekvensjustering mot HuHF.

| HuHF-posisjon | FTN-posisjon | HuHF | FTN-1 | FTN-2 | Forskjell mellom FTN-1 og FTN-2 | Ladning per underenhet ved full ionisering, FTN-1 / FTN-2 (avledet) |
|---|---|---|---|---|---|---|
| 118 | 114 | His | His | His | Ingen | Avhenger av His-modellen |
| 122 (inngang) | 118 | Thr | Glu | Gly | Glu ↔ Gly | −1 / 0 |
| 131 | 127 | Asp | Asn | Asp | Asn ↔ Asp | 0 / −1 |
| 134 | 130 | Glu | Gln | Glu | Gln ↔ Glu | 0 / −1 |
| 135 | 131 | Thr | Glu | Glu | Ingen | −1 / −1 |

**[Beregning]** Sekvensjustering og strukturell superponering gir samme tilordning ved alle sammenlignede trefoldsposisjoner, med forskyvningen +4 til HuHF-nummereringen. Sekvensidentiteten med HuHF er 55 % for FTN-1 og 61 % for FTN-2.

**[Beregning]** FTN-1 og FTN-2 er forskjellige i tre av de fem motivposisjonene. Ved posisjon 127 og 130 er forskjellene isostere: FTN-1 har amidene Asn og Gln, mens FTN-2 og HuHF har karboksylatene Asp og Glu. Ved inngangen (posisjon 118) har FTN-1 Glu og FTN-2 Gly, og begge skiller seg fra Thr i HuHF. Ved posisjon 131 har begge rundormproteinene Glu, mens HuHF har Thr135. His er bevart ved posisjon 114 (HuHF 118).

**[Beregning]** Ved full ionisering av Asp og Glu og nøytral His bærer motivet −2 e per underenhet i FTN-1, −3 e i FTN-2 og −2 e i HuHF. Det tilsvarer −6, −9 og −6 e per kanal (avledet). FTN-1 og HuHF har altså samme motivladning, men den er plassert ulikt. I FTN-1 sitter ladningene ved inngangen og ved posisjon 131, mens de i HuHF sitter i innsnevringen ved 131 og 134. Med pKₐ fra modellforbindelser har FTN-1 likevel 178 mV mer negativt gjennomsnittspotensial enn HuHF (tabell 8; avledet). Forskjellen må derfor skyldes plasseringen av ladningene, rester utenfor motivet eller begge deler. Materialet skiller ikke mellom disse bidragene.

**[Forsøk]** Ferroksidaseligandene er identiske i FTN-1 og FTN-2 (Mubarak et al. 2023). Prosjektets motivstreng for ferroksidasesenteret er EYEEHEQ i begge proteinene, som i HuHF (tabell 11). **[Uavklart]** Proteinene skiller seg også ved mange posisjoner utenfor kanalene. Materialet oppgir verken den parvise sekvensidentiteten mellom FTN-1 og FTN-2 eller en fullstendig liste over forskjeller nær trefoldskanalen. Asn106 i FTN-2, som er endret i varianten N106V, ligger utenfor kanalveggen (avsnitt I.1).

**Gjenstår.** Parvis identitet mellom FTN-1 og FTN-2 og en liste over forskjellige rester innenfor en fast avstand fra trefoldskanalen. Listen bør også omfatte andre skall av rester, slik at forskjeller i kanalveggen kan skilles fra forskjeller ellers i proteinet.

### I.5 Definisjon av trefoldsmotivet

**Definisjon.** Trefoldsmotivet består av de fem kanalposisjonene HuHF 118, 122, 131, 134 og 135. Det skrives som en streng med én bokstav per posisjon i denne rekkefølgen. Posisjonene tilordnes romlig etter superponering på HuHF-24-meren (3AJO) og kontrolleres mot sekvensjustering.

**Tabell 10.** Trefoldsmotivet i hovedstrukturene og strukturenes rolle i analysen.

| Struktur | Protein | Motiv (118, 122, 131, 134, 135) | Rolle |
|---|---|---|---|
| 3AJO | HuHF | HTDET | Referansekoordinatsystem og nummerering |
| 7A6A | HuHF K86Q | HTDET (samme sekvens i motivposisjonene) | Replikat, ikke uavhengig |
| 7USN | FTN-1 | HENQE | Hovedprotein |
| 7URH | FTN-2 | HGDEE | Hovedprotein |
| 8CU8 | FTN-2 | HGDEE (samme sekvens) | Replikat, ikke uavhengig |
| 3KA3, 2JD6, 1EUM | Frosk M, *P. furiosus*, *E. coli* | HTDES, AEAEW, DMNNQ | Uavhengig test (avsnitt I.8) |

**Posisjonsnivå og kjemisk nivå.** Motivet beskrives på to nivåer. Posisjonsnivået angir hvor i kanalveggen restene sitter, fra inngangen ved posisjon 122 til innsnevringen ved 131, 134 og 135. Det kjemiske nivået angir hvilke rester som sitter der. Materialet viser tre hovedtyper:

- **Karboksylattypen** har Asp131/Glu134. Den finnes i HuHF, FTN-2 og de øvrige dyre- og plantestrukturene i artssammenligningen. Innenfor denne typen varierer posisjon 122 (Thr, Ser eller Gly) og posisjon 135 (Thr, Ser eller Glu).
- **Amidtypen** har Asn131/Gln134 og finnes i FTN-1. Den kombineres med Glu både ved inngangen (122) og ved posisjon 135.
- **Typer uten karboksylatparet** finnes i kiselalgen og de prokaryote strukturene. De varierer mye.

**Kjernen i motivet.** Ut fra punkt I.1–I.4 har to deler av motivet størst vekt. Karboksylatparet ved 131/134 er den delen med mest eksperimentelle funksjonsdata (HuHF D131N og substitusjoner ved D131/E134). Inngangsposisjonen 122 bærer den største geometriske forskjellen mellom FTN-1 og FTN-2. Posisjon 118 er His i alle dyre- og plantestrukturene i materialet, og substitusjon av His118 i HuHF reduserte jerninkorporeringen (Levi et al. 1996). Posisjon 135 skiller rundormproteinene (Glu) fra HuHF (Thr).

**Kalibrering og uavhengig test.** Materialet beskriver ikke i detalj hvilke strukturer som ble brukt til å fastsette trefoldsposisjonene, i motsetning til firefoldsmotivet (avsnitt II.5). Referansekoordinatsystemet 3AJO og hovedproteinene FTN-1 og FTN-2 behandles derfor som kalibreringsgrunnlag. Replikatene 7A6A og 8CU8 gjelder de samme proteinene og regnes ikke som uavhengige. Froskeferritin (3KA3), *P. furiosus* (2JD6) og *E. coli* (1EUM) utgjør det uavhengige testsettet i den opprinnelige analysen. Motivstrengene for de øvrige strukturene i artssammenligningen er anvendelser av motivet og ikke tester av det (avsnitt I.7 og I.8). Kartleggingen på HuHF ga ikke grunn til å endre definisjonen (avsnitt I.6).

**Gjenstår.** Trefoldsposisjonene bør spesifiseres skriftlig med koordinater, tilordningsregel og kontroller, slik det er gjort for firefoldsmotivet. Spesifikasjonen bør låses før en ny uavhengig test på strukturer som ikke er brukt i utviklingen.

### I.6 Kartlegging av motivet på HuHF

**Tilordning.** **[Beregning]** I HuHF (3AJO) faller motivet på His118, Thr122, Asp131, Glu134 og Thr135 (HTDET). FTN-posisjonene overføres med forskyvningen +4, og sekvensjustering og strukturell superponering gir samme tilordning. Cα-RMSD mellom rundormens krystallstrukturer og 3AJO er 0,62–0,76 Å, godt under grensen på omtrent 2,5 Å der den romlige tilordningen blir usikker. 7A6A (HuHF K86Q) har de samme restene i motivposisjonene, fordi substitusjonen K86Q ligger utenfor motivet.

**Geometri og elektrostatikk i HuHF.** **[Beregning]** Flaskehalsen dannes av Glu134 i begge HuHF-modellene, med radius 0,97 Å i 3AJO og 0,64 Å i 7A6A. Den ytre delen av kanalen har gjennomsnittsradius 3,0 Å og ligger dermed mellom FTN-1 (2,5 Å) og FTN-2 (4,4 Å). Det innskrevne volumet er 509 Å³ i 3AJO og 416 Å³ i 7A6A. 3AJO ble bestemt ved røntgendiffraksjon ved pH 9,0 i 2 M MgCl₂, mens 7A6A ble bestemt med kryo-EM ved pH 7,6. **[Hypotese]** Forskjellen på 0,33 Å i flaskehalsradius kan skyldes slike forskjeller i betingelser og metode.

**[Beregning]** Med pKₐ fra modellforbindelser bærer Asp131- og Glu134-ringene til sammen −6 e, og gjennomsnittspotensialet i kanalen er −474 mV (nøytral His, pH 6,2). PROPKA predikerer at begge ringene er nøytrale, og da blir potensialet −44 mV.

**Forsøksdata på HuHF.** **[Forsøk]** HuHF er det proteinet i materialet der kjernen i trefoldsmotivet er best undersøkt ved mutagenese. D131N mister den raske oksidasjonsfasen (Bugg et al. 2026a), og substitusjoner ved D131/E134 halverer omtrent ferroksidaseaktiviteten (Levi et al. 1996, sammendrag). Ifølge sammendraget til Bugg et al. (2026a) forstyrrer D131N metallbindingen i trefoldskanalen og ferroksidasesenteret i HuHF, mens den tilsvarende varianten av mitokondrieferritin påvirkes mindre (referansekontroll).

**[Hypotese]** HuHF har lite negativt gjennomsnittspotensial med PROPKA (−44 mV), D131N har en tydelig mutasjonseffekt, og det langsomme FTN-1 har mer negativt potensial enn HuHF under alle åtte betingelser. Til sammen tyder dette på at lokal kjemi ved enkeltrester betyr mer enn det gjennomsnittlige kanalpotensialet. Et eksempel kan være at Fe²⁺ koordineres til karboksylatene. Den forstyrrede metallbindingen i HuHF D131N (Bugg et al. 2026a) er forenlig med tolkningen, men tolkningen er ikke testet direkte.

**Tilbakekobling til punkt 5.** Kartleggingen ga ikke grunn til å endre motivdefinisjonen. Alle fem posisjonene ble funnet i HuHF, og flaskehalsresten Glu134 ligger i en motivposisjon. Det samme gjelder flaskehalsrestene i de andre hovedstrukturene: Glu130 og Asp127 i FTN-2 (HuHF 134 og 131) og Glu131 eller Asn127 i FTN-1 (HuHF 135 og 131) (tabell 5; avledet). Motivet dekker dermed innsnevringen i alle fem modellene.

**Kalibrering og test holdes atskilt.** 3AJO er referansekoordinatsystemet, og HuHF-nummereringen definerer motivposisjonene. Kartleggingen på HuHF er derfor en konsistenskontroll og ikke en uavhengig test. 7A6A er et replikat av samme protein. Resultatet av den uavhengige testen er omtalt for seg i avsnitt I.8.

**Gjenstår.** Bugg et al. (2026a) har deponert krystallstrukturer av D131N-variantene, ifølge RCSB blant annet 9I1E (HuHF D131N) og 9I1D (mitokondrieferritin D131N) (referansekontroll). Strukturene kan analyseres med prosjektets geometri- og elektrostatikkmetoder for å skille geometriske fra elektrostatiske effekter av substitusjonen. Fulltekstene til Levi et al. (1996) og Bugg et al. (2026a), med figurer og tilleggsmateriale, trengs for å knytte effektstørrelsene til bestemte betingelser.

### I.7 Motiv og porestørrelse

Tabell 11 samler motivstrengene og de statiske kanalradiene for alle 15 deponerte 24-merer i artssammenligningen. Tabellen brukes også i avsnitt I.8, II.7 og II.8.

**Tabell 11.** Motiver og kanalradier i eksperimentelt bestemte 24-merer. Radiene gjelder én kanal av hver type per struktur.

| Struktur | PDB | Trefold | Firefold | Ferroksidase | R trefold (Å) | R firefold (Å) | Cα-RMSD mot HuHF (Å) |
|---|---|---|---|---|---|---|---|
| Humant H-ferritin | 3AJO | HTDET | LLH | EYEEHEQ | 0,97 | 0,86 | 0 |
| Frosk M | 3KA3 | HTDES | GLH | EYEEHEQ | 1,06 | 0,81 | 0,6 |
| Mus H (modifisert) | 3WNW | HTDET | MLH | EYEEHEQ | 0,92 | 0,67 | 0,3 |
| Humant mitokondrieferritin | 7O6D | HSDET | LLH | EYEEHEQ | 0,95 | 0,48 | 0,5 |
| Human L | 2FG4 | HSDET | GLL | YYEKGEE | 1,11 | 0,85 | 1,4 |
| Mus L | 1LB3 | HSDES | GLL | HYEKGEE | 0,96 | 1,09 | 0,8 |
| Hest L | 1IES | HSDES | LLL | YYEKGEE | 0,76 | 0,94 | 1,2 |
| Soyabønne SFER4 | 3A68 | HTDET | GHM | EYEEHEQ | 0,97 | 0,65 | 2,0 |
| *C. elegans* FTN-1 | 7USN | HENQE | LLE | EYEEHEQ | 0,59 | 0,66 | 0,8 |
| *C. elegans* FTN-2 | 7URH | HGDEE | VVE | EYEEHEQ | 0,91 | 1,14 | 0,6 |
| Kiselalge | 3E6S | DSMAN | LLS | EYEEHEQ | 0,71 | 1,03 | 4,7* |
| *E. coli* FtnA | 1EUM | DMNNQ | EF- | EYEEHEQ | 0,53 | 0,43 | 2,5* |
| *H. pylori* Pfr | 3BVE | KKFFN | L-- | EYEEHEQ | 0,29 | 1,22 | 4,4* |
| *T. maritima* | 1VLG | LSSKW | SQ- | EYEEHEQ | 0,70 | 1,61 | 4,0* |
| *P. furiosus* | 2JD6 | AEAEW | QMK | EYEEHEQ | 1,53 | 0,98 | 2,4 |

\* Stort avvik i hovedkjeden fra HuHF gir mer usikker romlig tilordning og dermed mer usikre motivbokstaver. Radiene er statiske og avviker noe fra gjennomsnittene over flere kanaler i tabell 5 og 15.

**Innenfor rundormparet.** **[Beregning]** Motivposisjon 122 faller sammen med den tydeligste geometriske forskjellen mellom proteinene. Glu118 i FTN-1 er den resten som når nærmest aksen ved inngangen (3,3 Å), mens Gly118 i FTN-2 ligger 6,9 Å unna. I de statiske modellene er det altså resten i motivposisjon 122 som bestemmer inngangsbredden. Det innskrevne volumet, 318 Å³ i FTN-1 mot 737–788 Å³ i FTN-2, er forenlig med dette. **[Hypotese]** Substitusjonene E118G i FTN-1 og G118E i FTN-2 vil endre inngangsbredden tilsvarende. Dette er ikke testet, verken med strukturell relaksasjon i beregninger eller i forsøk. **[Beregning]** Flaskehalsradien kan derimot ikke knyttes til motivet: forskjellen mellom HENQE (0,61 Å) og HGDEE (0,90 Å) er ikke større enn forskjellen mellom to modeller av samme protein (avsnitt I.2).

**På tvers av arter.** **[Beregning]** De ni strukturene med Asp131/Glu134-paret har flaskehalsradier fra 0,76 til 1,11 Å. De seks strukturene uten paret spenner fra 0,29 til 1,53 Å (avledet fra tabell 11). Intervallene overlapper, og den minste og den største radien finnes begge blant strukturene uten paret. Samme motiv kan dessuten gi ulike radier. Mus L og hest L har begge HSDES, men radiene er 0,96 og 0,76 Å. De to HuHF-modellene har samme sekvens og radiene 0,97 og 0,64 Å. Fire av de seks strukturene uten paret har så stort strukturavvik fra HuHF at motivbokstavene er usikre. Alle radiene gjelder én statisk kanal per struktur.

**Vurdering.** **[Beregning]** Motivet forklarer inngangsbredden i rundormparet, men ikke den statiske flaskehalsradien på tvers av strukturer. Variasjonen mellom modeller av samme protein er like stor som forskjellene mellom motivtypene. **[Uavklart]** Om inngangsbredden har betydning for hastigheten, drøftes i avsnitt I.9.

**Gjenstår.** Det gjenstår å beregne geometrien for FTN-1 E118G og FTN-2 G118E med strukturell relaksasjon, helst som radiusfordelinger fra molekyldynamikk. Artssammenligningen bør gjentas med gjennomsnitt over alle kanalene i hver struktur. Strukturer av FTN-1 under flere betingelser vil vise hvor robust flaskehalsen er.

### I.8 Overførbarhet til andre homooligomere ferritiner, inkludert Mucorales

**Uavhengig test.** **[Beregning]** I den opprinnelige uavhengige testen ble den romlige tilordningen av de fem posisjonene sammenlignet med sekvensjustering for tre strukturer som ikke var brukt i utviklingen. Samsvaret var 5 av 5 posisjoner for froskeferritin (3KA3), 4 av 5 for *P. furiosus* (2JD6) og 2 av 5 for *E. coli* (1EUM), til sammen 11 av 15 (avledet). Samsvaret var fullstendig for det nærmest beslektede proteinet (Cα-RMSD 0,6 Å) og lavere for de to prokaryote proteinene (2,4 og 2,5 Å). Testen kontrollerer at posisjonene lar seg tilordne konsistent. Den sier ingenting om funksjon.

**Motivet i andre ferritiner.** **[Beregning]** Tabell 11 viser fire mønstre (avledet):

- Asp131/Glu134-paret finnes i alle dyre- og plantestrukturene, det vil si H-, M-, mitokondrie- og L-kjeder samt soyabønne, og i FTN-2. Paret mangler i FTN-1, kiselalgen og de prokaryote strukturene.
- His118 er bevart i alle dyre- og plantestrukturene og i begge rundormproteinene, men ikke i kiselalgen og prokaryotene.
- Blant strukturene med paret varierer posisjon 122 og 135 mest.
- FTN-1 er det eneste dyreproteinet i materialet uten paret. Amider i begge posisjonene finnes ellers bare i *E. coli* (Asn/Asn), der tilordningen er usikker.

Undersøkelsen gjelder homopolymere 24-merer. I en heteropolymer kan en trefoldskanal bestå av ulike underenheter, og slike kanaler er ikke analysert.

**Mucorales.** **[Beregning]** Av 58 UniProt-oppføringer fra Mucorales med Pfam-domenet PF00210 ble 49 sekvenser beholdt, og 43 av dem hadde modeller i AlphaFold DB. Klyngeanalysen ga to store grupper, M1 og M2, og ni sekvenser i flere små klynger (tabell 12).

**Tabell 12.** Prosjektets foreløpige grupper av Mucorales-ferritiner. M1 og M2 er ikke det samme som klade I og II.

| Gruppe | Sekvenser | Identitet innad / mot HuHF | Ferroksidaseposisjoner | Trefold | Firefold |
|---|---|---|---|---|---|
| M1 | 28 (25 modellert) | 0,85 / 0,47–0,53 | EYEEHEQ (27 av 28) | HDDE[S/A/G/K] | LLQ |
| M2 | 12 (10 modellert) | 0,75 / 0,35–0,41 | Endret, oftest YYERHEK | Hydrofobe rester, His og Lys, f.eks. TIHKS | L[L/M][D/N] |
| Øvrige | 9 | Flere små klynger | Blandet | Blandet | Blandet |

Gjennomsnittlig identitet mellom M1 og M2 er 0,47. Der strukturell tilordning og sekvensjustering ga ulikt resultat, viser tabellen bokstavene fra sekvensjusteringen. Begge resultatene ligger i CSV-filen i `results/cross_species/`.

- **[Beregning]** M1 bevarer ferroksidaseligandene av H-typen og har karboksylater i trefoldskanalen. For M1 gir strukturell tilordning og sekvensjustering samme resultat i alle 25 modellene ved samtlige trefoldsposisjoner.
- **[Beregning]** M2 mangler karboksylatparet i trefoldskanalen. Gruppen mangler også ferroksidaseliganden Glu27 i alle sekvenser der posisjonen kunne bestemmes. Glu62 er erstattet i to tredeler av sekvensene, oftest av Arg.
- **[Uavklart]** P3 og hovedrapporten beskriver paret ved posisjon 131/134 i M1 som Asp/Asp. Motivstrengen HDDE[S/A/G/K] tilsier derimot Asp131/Glu134, som i HuHF, og en ekstra Asp ved inngangsposisjonen 122. Rapporten bruker motivstrengen, men uoverensstemmelsen må kontrolleres mot CSV-filen. M1 har uansett karboksylater ved både 131 og 134.
- **[Hypotese]** M2 kan være en ikke-katalytisk, L-lignende partner for M1 i heteropolymerer. Sammenstilling og aktivitet er ikke testet, og det er ukjent om M2 kan danne homopolymerer.
- **[Beregning]** Poreradius og potensial ble ikke beregnet for de predikerte modellene. Materialet gir derfor ikke grunnlag for å vurdere sammenhengen mellom motiv og porestørrelse i Mucorales.

**M1/M2 og klade I/II holdes atskilt.** Klade I og II er et upublisert funn fra prosjekteierens gruppe, og definisjonene og sekvenstilordningene foreligger ennå ikke. M1 og M2 er prosjektets egne, foreløpige klynger basert på sekvensidentitet. Alle utsagn om Mucorales i denne rapporten gjelder M1 og M2. Samsvaret med klade I og II er uavklart og kan først vurderes når tilordningene foreligger.

**Vurdering.** **[Beregning]** Posisjonsmotivet lar seg overføre sikkert til dyre- og plantestrukturer og med lavere sikkerhet til fjernt beslektede ferritiner. Karboksylattypen finnes i alle dyre- og plantestrukturene utenom FTN-1 og i M1. Den mangler i FTN-1, M2, kiselalgen og prokaryotene. Overførbarheten er dermed delvis.

**Gjenstår.** M1 og M2 bør sammenlignes med klade I og II når tilordningene foreligger, og uoverensstemmelsen om paret i M1 må avklares. Videre bør 24-merer av Mucorales-ferritinene bygges og relakseres, for M2 også heteropolymerer med M1, før kanalradier og potensial beregnes. Oligomeriseringen bør testes eksperimentelt. Den uavhengige testen bør utvides med flere strukturer som ikke er brukt i utviklingen.

### I.9 Kinetikk: ferroksidasjon og ionetransport

**Tabell 13.** Publiserte kinetikk- og aktivitetsdata i materialet.

| Protein og variant | Målt størrelse | Betingelser | Resultat | Kilde (materiale) |
|---|---|---|---|---|
| FTN-1 og FTN-2, villtype | Fe²⁺-oksidasjon (A₃₁₀) og O₂-forbruk (O₂-elektrode) | 50 mM MES pH 6,2; 150 mM NaCl; 20 °C; 2 µM protein; 48 Fe²⁺ per skall | FTN-2 oksiderer om lag ti ganger raskere enn FTN-1 og med tilsvarende hastighet som human H-kjede. Hovedteksten oppgir ingen hastighetskonstanter | Mubarak et al. 2023 (fulltekst uten tilleggsmateriale) |
| FTN-1 og FTN-2, villtype | Ekstinksjonskoeffisient per Fe ved 310 nm; Fe²⁺:O₂-støkiometri | Som over | 2430 ± 40 M⁻¹ cm⁻¹ (FTN-1) og 2670 ± 10 M⁻¹ cm⁻¹ (FTN-2). Fe²⁺:O₂ øker fra 2:1 til 4:1 med økende jernbelastning | Mubarak et al. 2023 |
| FTN-2 N106V | Progresjonskurve | Som over | Samsvarer med villtypen ved 2 s og avviker etter 10 s | Mubarak et al. 2023 |
| HuHF, villtype | Hastighetskonstant for ferroksidasjon | pH 6,5; 25 °C | (7,9 ± 0,4) × 10⁵ M⁻¹ s⁻¹ | Bugg et al. 2026a (fulltekst uten figurer og tilleggsmateriale) |
| Humant mitokondrieferritin, villtype | Hastighetskonstant for ferroksidasjon | Som for HuHF | (4,4 ± 0,1) × 10⁵ M⁻¹ s⁻¹ | Bugg et al. 2026a |
| HuHF D131N | Kinetiske faser | Ikke angitt i materialet | Den raske oksidasjonsfasen mangler | Bugg et al. 2026a |
| Humant mitokondrieferritin D131N | Kinetiske faser | Ikke angitt i materialet | Det raske Fe²⁺-opptaket er mindre påvirket enn i HuHF D131N | Bugg et al. 2026a (sammendrag, referansekontroll) |
| HuHF med substitusjoner ved D131/E134 (registrert som D131A/E134A) | Ferroksidaseaktivitet og jernopptak fra Fe(II)-løsning | Ikke tilgjengelig | Omtrent halvert | Levi et al. 1996 (sammendrag) |
| Frosk M E57A og E136A (indre overflate) | Dannelse og nedbrytning av diferrisk peroksomellomprodukt; mineralakkumulering | Ikke tilgjengelig | Redusert; høyere Fe²⁺-konsentrasjon kreves for metning. Tallverdier ikke innhentet | Behera og Theil 2014 (sammendrag) |
| HuHF E61A (ferroksidasesenteret) | Overføring av Fe³⁺ fra ferroksidasesenteret og mineralisering, fulgt med tidsoppløst røntgenkrystallografi | Ikke tilgjengelig | Sterkt svekket | Bugg et al. 2026b (sammendrag) |

**Ferroksidasjon er ikke det samme som ionetransport.** **[Forsøk]** Alle måledataene i tabell 13 gjelder ferroksidasjon eller samlet aktivitet. De bygger på dannelse av Fe³⁺-produkt (A₃₁₀), forbruk av O₂ eller relativ aktivitet. Ingen av kildene måler transport av Fe²⁺ gjennom en kanal direkte. Ferroksidasjonshastigheten omfatter innpassasje av Fe²⁺, binding i ferroksidasesenteret, reaksjon med O₂ og frigjøring av produktet. Endringen i Fe²⁺:O₂-støkiometri med økende jernbelastning og effekten av E61A på frigjøringen av Fe³⁺ illustrerer at målingene også fanger opp trinn etter innpassasjen.

**[Forsøk]** D131N er det sterkeste eksperimentelle holdepunktet i materialet for at kjemien i trefoldskanalen påvirker kinetikken. Mutasjonen kan likevel virke gjennom endret tilførsel av Fe²⁺, endret binding i eller nær kanalen eller begge deler, og ferroksidasjonsmålinger alene skiller ikke mellom disse mulighetene. Bugg et al. (2026a) omtaler kinetikken som translokasjon av Fe²⁺ gjennom proteinskallet. Det målte signalet er likevel en rask fase i opptaks- og oksidasjonsforløpet, så transporten er utledet og ikke målt direkte. **[Litteraturberegning]** Selve transportprosessen er i materialet hovedsakelig undersøkt med beregninger og simuleringer (Takahashi og Kuyucak 2003; Chandramouli et al. 2016, 2019). Chandramouli et al. (2016) kombinerte simuleringene med mutagenese og kinetiske målinger. Hvilke størrelser som ble målt, er ikke kontrollert i fulltekst. Et direkte transportmål krever en avlesning som skiller innpassasje fra oksidasjon. Eksempler er en Fe²⁺-sensitiv indikator i proteinhulrommet eller varianter med inaktivert ferroksidasesenter. Slike data finnes ikke i materialet.

**Sammenligning på tvers av studier.** Betingelsene er ulike. Mubarak et al. (2023) målte ved pH 6,2 og 20 °C, mens Bugg et al. (2026a) målte ved pH 6,5 og 25 °C. Proteinkonsentrasjon og jernbelastning er i materialet bare oppgitt for den første studien. Tall fra ulike artikler kan derfor ikke sammenlignes direkte, og vurderingene nedenfor bygger på sammenligninger innenfor samme studie.

**Kobling til trefoldskanalen.**

- **Mubarak et al. (2023).** **[Beregning]** Det raske FTN-2 har bredere inngang (Gly118), karboksylatpar i innsnevringen og større flaskehalsradius (0,90 mot 0,61 Å) enn FTN-1. Retningen er forenlig med forfatternes hypotese. Flaskehalsforskjellen ligger likevel innenfor variasjonen mellom modeller av samme protein, og gjennomsnittspotensialet følger ikke hastighetene (avsnitt I.3).
- **Bugg et al. (2026a).** **[Beregning]** Humant mitokondrieferritin har om lag 0,56 ganger hastighetskonstanten til HuHF (avledet: 4,4/7,9). Likevel har det nesten samme trefoldsradius (0,95 mot 0,97 Å), samme karboksylatpar (HSDET mot HTDET) og samme ferroksidasemotiv (tabell 11). Trefoldsgeometrien forklarer dermed ikke forskjellen mellom disse to proteinene. D131N har dessuten mindre effekt i mitokondrieferritin enn i HuHF, selv om begge har Asp131/Glu134-paret (sammendrag). Konteksten utenfor motivet påvirker altså effekten av samme substitusjon.
- **På tvers av studiene.** **[Beregning]** De raske proteinene FTN-2 og HuHF har bredere flaskehals i trefoldskanalen enn FTN-1. Grunnlaget er likevel utilstrekkelig til å påvise en sammenheng. Utvalget er lite, alle de statiske radiene er mindre enn radien til hydrert Fe²⁺, og ferroksidasesenteret påvirker også hastigheten.

**Vurdering.** **[Forsøk]** Det finnes eksperimentelle holdepunkter for at kjemien i trefoldskanalen påvirker ferroksidasjonskinetikken, nemlig D131N og substitusjonene ved D131/E134 i HuHF. **[Uavklart]** Ingen data i materialet måler ionetransporten direkte, og hastighetsforskjellen mellom FTN-1 og FTN-2 kan ikke tilskrives trefoldskanalen alene.

**Gjenstår.** Tilleggsmaterialet til Mubarak et al. (2023) kan inneholde hastighetskonstanter. I tillegg trengs figurene og tilleggsmaterialet til Bugg et al. (2026a) og fulltekstene til Levi et al. (1996) og Behera og Theil (2014). Variantene FTN-1 N127D/Q130E og E118G og FTN-2 D127N/E130Q og G118E bør måles med stoppstrømning under identiske betingelser. Endelig trengs direkte målinger av Fe²⁺-innpassasje som skiller transport fra oksidasjon.

### Delkonklusjon for trefoldskanalen

Sekvens og struktur viser sikkert at FTN-1 og FTN-2 skiller seg ved inngangen (Glu118 mot Gly118) og i innsnevringen (Asn127/Gln130 mot Asp127/Glu130). Den bredere inngangen i FTN-2 er det mest robuste geometriske funnet, mens forskjellen i flaskehalsradius har svak støtte. Det statiske kanalpotensialet avhenger sterkt av protoneringsmodellen. FTN-1 er mer negativt enn det like raske HuHF under alle åtte betingelser, så potensialet følger ikke ferroksidasjonshastighetene. Forsøk med HuHF viser at kanalkjemien kan påvirke kinetikken. Ingen av dataene måler ionetransport direkte, og de statiske beregningene forklarer ikke den omtrent tidoble hastighetsforskjellen mellom FTN-1 og FTN-2.

## Del II – Firefoldskanalen

### II.1 Rester som litteraturen knytter til porestrukturen

**Litteraturgrunnlaget.** Materialet inneholder ingen funksjonelle forsøk med enkeltrester i firefoldskanalen. **[Litteraturberegning]** Takahashi og Kuyucak (2003) vurderte både trefolds- og firefoldskanalene ut fra elektrostatiske beregninger. Ifølge sammendraget er firefoldskanalen ugjennomtrengelig for alle kationer, med mulig unntak av protoner. Forfatterne foreslår at den danner en «protonkjede» som letter transporten av protoner inn og ut av ferritin under jernavsetningen (referansekontroll). Chandramouli et al. (2016) beskriver trefoldskanalen som den eneste jerngjennomtrengelige kanalen i virveldyrferritiner. Det innebærer at firefoldskanalen ikke leder Fe²⁺ i disse proteinene (sammendrag). **[Forsøk]** De deponerte strukturene viser at His173 kjennetegner firefoldskanalen i H-, M- og mitokondriekjeder fra dyr, mens *C. elegans* har Glu i den tilsvarende posisjonen (tabell 11).

**Strukturell identifikasjon.** **[Beregning]** Fordi funksjonsdata mangler, ble kanalrestene identifisert strukturelt. Posisjonene 158, 162 og 166 i FTN tilsvarer Leu165, Leu169 og His173 i HuHF (tabell 14). Sekvensjustering og strukturell superponering gir samme tilordning, med forskyvningen +7.

**Tabell 14.** Firefoldsposisjonene.

| FTN-posisjon | HuHF-posisjon | Plassering | HuHF | FTN-1 | FTN-2 |
|---|---|---|---|---|---|
| 158 | 165 | Ytre pore | Leu | Leu | Val |
| 162 | 169 | Indre pore | Leu | Leu | Val |
| 166 | 173 | Indre ende | His | Glu | Glu |

**Hypotese i materialet.** **[Hypotese]** En bredere firefoldspore i FTN-2 kan lette utstrømmingen av vann eller protoner og dermed bidra til høyere omsetningshastighet. Hypotesen bygger på strukturdata og er i tråd med forslaget om en protonkjede fra Takahashi og Kuyucak (2003), som også bygger på beregninger. Den er ikke testet i prosjektets beregninger eller i forsøk.

**Gjenstår.** En målrettet gjennomgang av funksjonsdata for firefoldskanalen, for eksempel substitusjoner ved HuHF-posisjon 165, 169 og 173 eller tilsvarende posisjoner i andre ferritiner. Gjennomgangen bør også omfatte data om protonfrigjøring under ferroksidasjon.

### II.2 Radiusprofiler, flaskehalsradier og porevolum

**Tabell 15.** Geometri i firefoldskanalen. Verdiene er gjennomsnitt over de seks symmetrirelaterte kanalene i intervallet z = 36,75–57,25 Å.

| PDB | Protein | Flaskehalsradius (Å) | Trangeste punkt | Radius langs bredeste vei i 3D (Å) | Innskrevet volum (Å³) | Volum av frie voksler (Å³) |
|---|---|---|---|---|---|---|
| 3AJO | HuHF | 0,86 | His173 (z 42,0) | 0,85 | 255 | 1018 |
| 7USN | FTN-1 | 0,67 | Leu162 (z 47,1) | 0,63 | 280 | 1003 |
| 7URH | FTN-2 | 1,16 | Glu166 (z 40,5) | 1,14 | 308 | 1066 |
| 8CU8 | FTN-2 (kryo-EM) | 1,56 | Glu166 (z 41,3) | 1,55 | 341 | 1095 |

**Flaskehalsen.** **[Beregning]** FTN-1 har den trangeste firefoldsporen (0,67 Å), med flaskehalsen ved Leu162. FTN-2 har 1,16 Å i 7URH og 1,56 Å i 8CU8, med flaskehalsen ved Glu166 i den indre enden. HuHF har 0,86 Å ved His173. Forskjellen mellom FTN-2 (7URH) og FTN-1 er 0,49 Å, og de to FTN-2-modellene skiller seg med 0,40 Å (avledet). Begge FTN-2-modellene har videre pore enn FTN-1.

**Hvor innsnevringen ligger.** **[Beregning]** I FTN-1 er poren smalere enn 1 Å ved både Leu162 og Leu158. FTN-2 har en radius på om lag 1,7 Å eller mer ved de tilsvarende valinene. Det trangeste punktet ligger dermed midt i kanalen i FTN-1 (z = 47,1 Å) og i den indre enden i FTN-2 (z = 40,5–41,3 Å), 6–7 Å lenger inn (avledet). Ved posisjon 158 og 162 er forskjellen mellom proteinene minst 0,7 Å (avledet). Det er mer enn variasjonen mellom de to FTN-2-modellene ved flaskehalsen. Forskjellen i firefoldsporen har derfor bedre støtte enn forskjellen i flaskehalsradius i trefoldskanalen. FTN-1 er likevel representert ved bare én struktur.

**Passasje av vann.** **[Beregning]** Et vannmolekyl har en radius på om lag 1,4 Å. Blant de fire statiske modellene er det bare 8CU8, med 1,55 Å langs bredeste vei, som tillater at en kule av denne størrelsen passerer gjennom hele intervallet. Sidekjedebevegelser ble ikke modellert.

**Volum.** **[Beregning]** Det innskrevne volumet er 255–341 Å³, og volumet av frie voksler er 1003–1095 Å³. Volumforskjellene er små sammenlignet med forskjellene i flaskehalsradius. FTN-2 (7URH) har 10 % større innskrevet volum og 6 % større voksvolum enn FTN-1 (avledet). HuHF har minst innskrevet volum, selv om flaskehalsen er videre enn i FTN-1. Volumet og flaskehalsen beskriver dermed ulike egenskaper ved poren.

**Robusthet.** **[Beregning]** I alle fire modellene er radius langs bredeste vei lik eller litt mindre enn flaskehalsradien fra plananalysen. Verdiene for én kanal i artssammenligningen (tabell 11) avviker med høyst 0,02 Å fra gjennomsnittene over seks kanaler (avledet). Firefoldsgeometrien er ikke kontrollert med et eksternt program, fordi CAVER bare ble kjørt for trefoldskanalen. HuHF-replikatet 7A6A inngår heller ikke i firefoldsgeometrien. Alle radiene gjelder én statisk modell per struktur.

Figuren `fig12` viser profilene, og tabellene ligger i `results/fourfold/`.

**Gjenstår.** Firefoldsgeometrien bør kontrolleres eksternt med CAVER, HOLE eller MOLE. Den bør også beregnes for 7A6A og for flere FTN-1-strukturer. Molekyldynamikk kan gi radiusfordelinger og vise hvor ofte vann passerer.

### II.3 Rester, ladninger og potensial langs poreaksen

**FTN-2 som utgangspunkt.** **[Beregning]** Fra den indre enden og utover består firefoldskanalen i FTN-2 av Glu166-ringen og deretter Val162 og Val158. Glu166 danner flaskehalsen (z = 40,5 Å i 7URH). Ringen består av fire rester og bærer −4 e når alle er ioniserte. Valinringene er upolare og uladde. FTN-1 har den samme Glu166-ringen, men Leu ved 162 og 158, og flaskehalsen ligger ved Leu162. HuHF har His173 i den indre enden og Leu169 og Leu165 utenfor. PROPKA anslår pKₐ for His173 til 2,0, så His173 er nøytral i de relevante beregningene.

**Polaritet.** **[Beregning]** Alle fire modellene går fra en polar indre ende til en nesten helt upolar ytre pore (tabell 16). FTN-1 og FTN-2 har tilsvarende polaritet i alle tre områdene, men ulik porestørrelse. Val er minst like hydrofobt som Leu på Kyte–Doolittle-skalaen (4,2 mot 3,8; Kyte og Doolittle 1982). Forskjellen mellom proteinene gjelder altså størrelsen på sidekjedene og ikke polariteten.

**Tabell 16.** Andel upolare atomer i kanalveggen.

| Område (z, Å) | HuHF | FTN-1 | FTN-2 (7URH) | FTN-2 (8CU8) |
|---|---|---|---|---|
| Indre, 36,75–43,5 | 0,38 | 0,46 | 0,46 | 0,38 |
| Midtre, 43,5–49,5 | 0,86 | 0,97 | 0,95 | 0,90 |
| Ytre, 49,5–57,25 | 1,00 | 0,98 | 1,00 | 0,99 |

**Potensial.** Tabell 17 viser potensialet ved de tre motivposisjonene.

**Tabell 17.** Potensial langs firefoldsaksen (mV), med pKₐ fra modellforbindelser, pH 6,2 og nøytral His. For HuHF gjelder posisjonene 173, 169 og 165.

| Struktur | φ ved 166 | φ ved 162 | φ ved 158 | φ(158) − φ(166) | Gjennomsnitt i intervallet |
|---|---|---|---|---|---|
| HuHF | −604 | −239 | −50 | +554 | −210 |
| FTN-1 | −685 | −501 | −124 | +561 | −390 |
| FTN-2 (7URH) | −570 | −350 | −97 | +473 | −304 |
| FTN-2 (8CU8) | −520 | −325 | −86 | +434 | −299 |

- **[Beregning]** Potensialet er mest negativt i den indre enden og nærmer seg null ved den ytre overflaten. Fra posisjon 166 til 158 øker det med 434–561 mV. I den statiske modellen trekkes et kation innover, og et proton på vei utover må bevege seg mot høyere potensial.
- **[Beregning]** FTN-1 har mer negativt potensial enn FTN-2 gjennom hele kanalen, selv om begge har Glu166-ringen. Med bare Glu166-ladningene er potensialet ved 166 −543 mV i FTN-1 og −517 mV i FTN-2. Ringen står dermed for om lag 79 % og 91 % av potensialet der (avledet). Gitt samme dielektriske modell i begge beregningene er den lineariserte ligningen lineær i ladningene. De øvrige ladningene bidrar da med −142 mV i FTN-1 og −53 mV i FTN-2 ved posisjon 166 (avledet). Materialet identifiserer ikke hvilke rester som gir det ekstra bidraget i FTN-1.
- **[Beregning]** Valget mellom PROPKA og pKₐ fra modellforbindelser endrer gjennomsnittet i intervallet med under 40 mV for rundormproteinene. Firefoldskanalen er altså langt mindre følsom for protoneringsmodellen enn trefoldskanalen, der endringen var 255–464 mV.
- **[Beregning]** Settes alle fire His173 i HuHF til +1, skifter potensialet fortegn og blir +1730 mV ved posisjon 173. Med pKₐ 2,0 er nøytral His den relevante tilstanden, og det protonerte tilfellet er en grenseverdi. Endringen på 2334 mV fra fire ladninger (avledet) viser hvor følsomt kontinuumpotensialet er nær ladde grupper.
- **[Beregning]** PROPKA anslår pKₐ for Glu166 til 6,1 i både FTN-1 og FTN-2. Det er nær forsøks-pH på 6,2, men alle fire restene er ionisert i beregningene. Henderson–Hasselbalch-ligningen gir om lag 56 % ionisering per rest dersom restene titreres uavhengig av hverandre (avledet overslag). Delvis protonering vil gjøre den indre enden mindre negativ. Modellen med alle fire rester ladet er derfor en øvre grense for ringens ladningsbidrag.

**Vann langs aksen og forutsetninger for en protonkjede.** Tabell 18 viser de deponerte vannmolekylene i kanalen. Analysen omfatter bare statiske trekk.

**Tabell 18.** Deponerte vannmolekyler i firefoldskanalen. Intervallet er 20,5 Å langt, og to vannmolekyler regnes som forbundet når avstanden mellom oksygenatomene er høyst 3,5 Å.

| PDB | Vannmolekyler i kanalen (spenn over seks kanaler) | Lengste sammenhengende vannklynge langs aksen (Å) | Minste verdi av de største vannfrie avstandene (Å) |
|---|---|---|---|
| 3AJO | 8 | 0 | 16,7 |
| 7USN | 1–3 | 0,7 | 16,0 |
| 7URH | 4–16 | 2,7 | 10,9 |
| 8CU8 | 4 | 0 | 19,6 |

**[Beregning]** Ingen av strukturene har en sammenhengende kjede av ordnede vannmolekyler gjennom kanalen. Selv i den gunstigste kanalen finnes et vannfritt spenn på 10,9 Å (7URH), mer enn halvparten av intervallet (avledet). Den upolare ytre delen mangler donorer og akseptorer i proteinet, så en statisk hydrogenbindingskjede kan ikke identifiseres. **[Hypotese]** En dynamisk protonkjede kan likevel forekomme. At et vannmolekyl mangler i et tetthetskart, betyr ikke at området er tørt. Kontinuumelektrostatikk beskriver heller ikke protonoverføring. En test krever molekyldynamikk med eksplisitt vann og, for selve protonoverføringen, en reaktiv metode eller QM/MM.

**Gjenstår.** Glu166-ringen bør titreres med kobling mellom de fire restene. Det ekstra negative bidraget i FTN-1 bør dekomponeres per rest. Molekyldynamikk med eksplisitt vann trengs for å undersøke vannbesetting og eventuelle protonkjeder, og en reaktiv metode eller QM/MM trengs for selve protonoverføringen.

### II.4 Sekvensjustering av de relevante restene

**Tabell 19.** Firefoldsposisjonene i FTN-1 og FTN-2 etter sekvensjustering mot HuHF. Hydrofobisitet etter Kyte og Doolittle (1982).

| HuHF-posisjon | FTN-posisjon | HuHF | FTN-1 | FTN-2 | Forskjell mellom FTN-1 og FTN-2 | Kyte–Doolittle-verdi, FTN-1 / FTN-2 |
|---|---|---|---|---|---|---|
| 165 | 158 | Leu | Leu | Val | Leu ↔ Val | 3,8 / 4,2 |
| 169 | 162 | Leu | Leu | Val | Leu ↔ Val | 3,8 / 4,2 |
| 173 | 166 | His | Glu | Glu | Ingen | −3,5 / −3,5 |

**[Beregning]** Sekvensjustering og strukturell superponering gir samme tilordning, med forskyvningen +7 til HuHF-nummereringen.

**[Beregning]** FTN-1 og FTN-2 skiller seg i to av tre firefoldsposisjoner, og begge ligger i den upolare delen av kanalen. Val har en metylengruppe mindre i sidekjeden enn Leu og er forgrenet allerede ved Cβ. Substitusjonen gir dermed en mindre sidekjede med minst like høy hydrofobisitet. Fire underenheter danner hver firefoldskanal, så hver posisjon er en ring av fire rester. Forskjellen utgjør dermed åtte Leu/Val-bytter per kanal (avledet).

**[Beregning]** Ved posisjon 166 har begge rundormproteinene Glu, mens HuHF har His173. Den indre enden er derfor sur i begge rundormproteinene (PROPKA-pKₐ 6,1) og nøytral i HuHF (PROPKA-pKₐ 2,0). Ved posisjon 165 og 169 ligner HuHF FTN-1 (Leu/Leu), mens HuHF skiller seg fra begge rundormproteinene ved 173.

**[Beregning]** Til sammen skiller FTN-1 og FTN-2 seg i tre trefoldsposisjoner (118, 127 og 130) og to firefoldsposisjoner (158 og 162), mens ferroksidaseligandene er identiske. Forskjeller utenfor kanalene er ikke kvantifisert i materialet (avsnitt I.4).

**Gjenstår.** Det gjenstår å kartlegge restene i andre skall rundt firefoldskanalen, særlig naborester som kan påvirke konformasjonen til Leu- og Val-sidekjedene. Forskjeller mellom FTN-1 og FTN-2 nær kanalen bør også kartlegges.

### II.5 Definisjon av firefoldsmotivet

**Definisjon.** **[Beregning]** Firefoldsmotivet består av tre romlige posisjoner, F1, F2 og F3. Posisjonene er definert av de gjennomsnittlige sylindriske Cα-koordinatene for restene 158, 162 og 166 i 7USN og 7URH. For hver motivposisjon velges resten med nærmest Cα, uten bruk av sekvensdata. Deretter kontrolleres to krav:

- **(a)** sidekjeden inngår i kanalveggen
- **(b)** sekvensjusteringen tilordner resten til den tilsvarende HuHF-posisjonen 165, 169 eller 173

Motivstrengen skrives i rekkefølgen F1, F2, F3, som tilsvarer HuHF 165, 169 og 173. Strengene er LLH for HuHF, LLE for FTN-1 og VVE for FTN-2. Posisjonene er definert uten HuHF-koordinater, mens kontroll (b) bruker HuHF-nummereringen som referanse.

**Datasett.** Strukturene ble delt i fire grupper før testen:

- **Utvikling (kalibrering):** 7USN og 7URH. Disse strukturene definerer posisjonene, så fullt samsvar er forventet.
- **Samme protein med annen metode:** 8CU8, FTN-2 bestemt med kryo-EM. Strukturen er ikke uavhengig.
- **På tvers av arter:** 3AJO og 7A6A (HuHF). De er ikke uavhengige av kontroll (b), fordi HuHF-nummereringen er referansen.
- **Uavhengig test:** 3KA3 (frosk), 1EUM (*E. coli*) og 2JD6 (*P. furiosus*).

**Låst tilordningsregel.** Nærmeste-Cα-regelen ble fastlagt før testen og beholdt gjennom hele analysen, også der den ga feil resultat (avsnitt II.6). Dermed er testen ikke tilpasset testdataene.

**Revidert beskrivelse etter testen.** **[Beregning]** I testen hadde F2 en hydrofob eller upolar sidekjede i alle strukturer der posisjonen ble funnet (Leu, Val, Phe og Met). Kjemien ved F3 varierte (Glu, His og Lys). P2 konkluderer derfor at den overførbare delen av motivet består av de romlige posisjonene og den upolare karakteren ved F2, mens resttypene ellers varierer. **[Uavklart]** Denne beskrivelsen ble formulert etter at resultatene fra det uavhengige testsettet var kjent. Den er dermed tilpasset testdataene og må prøves på nye strukturer før den kan regnes som validert. Avsnitt II.8 viser en første etterprøving på de øvrige strukturene i artssammenligningen.

**Posisjonsnivå og kjemisk nivå.** Som for trefoldskanalen skilles det mellom posisjonsnivået, altså de tre romlige posisjonene, og det kjemiske nivået, altså restene i dem. I HuHF og rundormproteinene er F1 og F2 upolare, mens F3 er polar eller ladet (His eller Glu).

**Gjenstår.** Den reviderte beskrivelsen og eventuelle nye tilordningsregler må låses før en ny uavhengig test. Kriteriet for kontroll (a) bør dokumenteres kvantitativt, for eksempel som en avstandsgrense til kanalaksen.

### II.6 Kartlegging av motivet på HuHF

**Tabell 20.** Firefoldsmotivet i alle datasettene. Tegnet ✗ betyr at resten ikke består begge kontrollene, og «bare (a)» eller «bare (b)» angir hvilken kontroll resten består.

| Datasett | Struktur | F1 (158) | F2 (162) | F3 (166) | Består begge kontrollene |
|---|---|---|---|---|---|
| Utvikling | 7USN | Leu158 | Leu162 | Glu166 | 3/3 |
| Utvikling | 7URH | Val158 | Val162 | Glu166 | 3/3 |
| Samme protein, kryo-EM | 8CU8 | Gly159 ✗ | Val162 | Glu166 | 2/3 |
| På tvers av arter | 3AJO, 7A6A | Leu165 | Leu169 | His173 | 3/3 hver |
| Uavhengig | 3KA3 (frosk) | Gly162 ✗ | Leu165 | His169 | 2/3 |
| Uavhengig | 1EUM (*E. coli*) | Glu149, bare (a) | Phe153 | Glu157, bare (b) | 1/3 |
| Uavhengig | 2JD6 (*P. furiosus*, arke) | Gln149 | Met153 | Lys156, bare (a) | 2/3 |

**HuHF.** **[Beregning]** I begge HuHF-modellene faller de tre posisjonene på Leu165, Leu169 og His173, og alle restene består begge kontrollene. Kontroll (b) er triviell for HuHF, fordi HuHF-nummereringen er referansen. Det informative resultatet er derfor kontroll (a): posisjonene som ble definert fra rundormstrukturene, faller på rester i kanalveggen også i HuHF. I HuHF ligger flaskehalsen ved F3 (His173; 0,86 Å; z = 42,0 Å). Den indre enden er polar, med 0,38 i andel upolare atomer, mens den ytre poren er helt upolar (1,00). Potensialet er −604, −239 og −50 mV ved posisjon 173, 169 og 165 med nøytral His.

**8CU8 avslører en svakhet ved regelen.** **[Beregning]** I 8CU8 velger nærmeste-Cα-regelen Gly159 ved F1 i stedet for Val158, fordi Cα i naboresten ligger nærmest motivposisjonen. Det samme skjer ved F1 i froskeferritin (Gly162). 8CU8 og 7URH er det samme proteinet, så feilen skyldes tilordningsregelen og ikke en biologisk forskjell.

**Tilbakekobling til punkt 5.** **[Hypotese]** Feilene ved F1 kunne trolig vært unngått med en regel basert på sidekjedens plassering i kanalveggen i stedet for på Cα. En slik endring ville imidlertid bygge på erfaringer fra replikat- og teststrukturene og ble derfor ikke innført. Hvis regelen endres, må den låses og prøves på et nytt, uavhengig testsett.

**Kalibrering og test holdes atskilt.** Tabell 20 viser resultatene gruppert etter datasett. Bare de tre uavhengige strukturene inngår i testresultatet (avsnitt II.8). Resultatene for 8CU8 og HuHF er konsistenskontroller og ikke tester.

**Gjenstår.** En regel som bruker sidekjedens plassering, bør prøves etter at den er låst og før den brukes på nye data. Firefoldsgeometrien bør også beregnes for 7A6A. Til slutt bør det dokumenteres hvordan kontroll (a) er vurdert for Gly-rester, som ikke har noen sidekjede.

### II.7 Motiv og porestørrelse

**Innenfor rundormparet.** **[Beregning]** Med Leu158 og Leu162 er poren i FTN-1 smalere enn 1 Å ved begge posisjonene, og flaskehalsen ligger ved Leu162 (0,67 Å). Med Val158 og Val162 er poren i FTN-2 minst 1,7 Å ved de samme posisjonene, og flaskehalsen flyttes til Glu166 (1,16 Å i 7URH og 1,56 Å i 8CU8). Polariteten er den samme i begge proteinene. Dette er den tydeligste sammenhengen mellom motiv og porestørrelse i materialet. I trefoldskanalen påvirker motivet bare inngangsbredden, mens Leu/Val-forskjellen her påvirker både flaskehalsen og radien gjennom den ytre poren. **[Hypotese]** At sammenhengen skyldes sidekjedestørrelsen, er rimelig, men ikke testet med substitusjoner, verken i beregninger med strukturell relaksasjon eller i forsøk. FTN-1 er dessuten representert ved én struktur.

**På tvers av arter.** **[Beregning]** Firefoldsradiene i tabell 11, målt i én kanal per struktur, varierer fra 0,43 til 1,61 Å. Motivstrengen forutsier ikke radien:

- HuHF og humant mitokondrieferritin har samme motiv (LLH), men radiene er 0,86 og 0,48 Å.
- Mus H (MLH; 0,67 Å) har omtrent samme radius som FTN-1 (LLE; 0,66 Å), selv om F1 og F3 er ulike.
- L-kjedene (GLL, GLL og LLL) har radier fra 0,85 til 1,09 Å.
- De største radiene finnes i prokaryote strukturer med usikker tilordning (*T. maritima* 1,61 Å og *H. pylori* 1,22 Å).
- Gly ved F1 hos frosk, human L, mus L og soyabønne kan skyldes tilordningsregelen (avsnitt II.6). Disse bokstavene er derfor usikre.

**Vurdering.** **[Beregning]** Innenfor rundormparet følger porestørrelsen motivet (Leu mot Val). På tvers av arter forutsier motivstrengen ikke radien, og identiske motiver kan gi svært ulike radier, som LLH med 0,86 og 0,48 Å. **[Hypotese]** Rester utenfor motivet, krystallisasjonsbetingelser og usikker tilordning kan forklare denne variasjonen.

**Gjenstår.** Leu/Val-bytter bør beregnes med strukturell relaksasjon i begge rundormproteinene, helst som radiusfordelinger fra molekyldynamikk. Flere FTN-1-strukturer trengs. Artssammenligningen bør gjentas med gjennomsnitt over alle seks kanaler og kontrolleres eksternt. Det bør også undersøkes hvorfor humant mitokondrieferritin har trangere firefoldspore enn HuHF med samme motiv.

### II.8 Overførbarhet til andre homooligomere ferritiner, inkludert Mucorales

**Uavhengig test.** **[Beregning]** I de tre uavhengige strukturene besto fem av ni posisjoner begge kontrollene (tabell 20): 2 av 3 for frosk, 1 av 3 for *E. coli* og 2 av 3 for *P. furiosus*. Feilene har to årsaker. I froskeferritin valgte nærmeste-Cα-regelen en nabo til resten i kanalveggen (F1). I de prokaryote strukturene stemte romlig posisjon og sekvensjustering ikke overens (F1 og F3 hos *E. coli*, F3 hos *P. furiosus*). Samsvaret er lavere enn for trefoldsmotivet, med 5 av 9 posisjoner mot 11 av 15 (avledet).

**F2 er den mest overførbare posisjonen.** **[Beregning]** I alle strukturene i P2 der F2 ble funnet, har posisjonen en upolar sidekjede (Leu, Val, Phe eller Met). Kjemien ved F3 varierer (Glu, His eller Lys).

**Etterprøving av den reviderte beskrivelsen.** **[Beregning]** Ni strukturer i artssammenligningen inngikk ikke i P2: 3WNW, 7O6D, 2FG4, 1LB3, 1IES, 3A68, 3E6S, 3BVE og 1VLG. De gir en første etterprøving av beskrivelsen med upolar F2, som ble formulert etter testen i P2. F2 (HuHF 169) ble identifisert i åtte av de ni strukturene. Seks av dem har Leu, men soyabønne har His og *T. maritima* Gln (tabell 21). Beskrivelsen holder dermed ikke uten unntak. To forbehold gjelder: P3 rapporterer ikke de to kontrollene for disse strukturene, og tilordningen for *T. maritima* er usikker (Cα-RMSD 4,0 Å). For soyabønne er Cα-RMSD 2,0 Å, altså under grensen der tilordningen regnes som usikker.

**Tabell 21.** F2 (HuHF 169) i strukturer som ikke inngikk i utviklingen eller testen av firefoldsmotivet (avledet fra tabell 11).

| Struktur | PDB | F2 | Upolar | Cα-RMSD mot HuHF (Å) |
|---|---|---|---|---|
| Mus H (modifisert) | 3WNW | Leu | Ja | 0,3 |
| Humant mitokondrieferritin | 7O6D | Leu | Ja | 0,5 |
| Human L | 2FG4 | Leu | Ja | 1,4 |
| Mus L | 1LB3 | Leu | Ja | 0,8 |
| Hest L | 1IES | Leu | Ja | 1,2 |
| Soyabønne SFER4 | 3A68 | His | Nei | 2,0 |
| Kiselalge | 3E6S | Leu | Ja | 4,7* |
| *H. pylori* Pfr | 3BVE | Ikke identifisert | – | 4,4* |
| *T. maritima* | 1VLG | Gln | Nei | 4,0* |

\* Usikker romlig tilordning (Cα-RMSD over omtrent 2,5 Å).

**Uoverensstemmelse for *E. coli*.** **[Uavklart]** For 1EUM finner P2 Glu157 ved F3, med bare kontroll (b) bestått. Motivstrengen i P3 har derimot `-` i samme posisjon (EF-). For de andre strukturene som inngår i begge analysene, stemmer motivbokstavene overens. P2 bruker posisjoner definert fra rundormstrukturene, mens P3 tilordner etter superponering på HuHF, og forskjellen i prosedyre kan være årsaken. Materialet dokumenterer ikke årsaken.

**Mønstre i artssammenligningen.** **[Beregning]** His173 kjennetegner H-, M- og mitokondriekjeder fra dyr (HuHF, frosk M, mus H og humant mitokondrieferritin). *C. elegans* har Glu i den tilsvarende posisjonen og L-kjedene Leu. Soyabønne har Met, kiselalgen Ser og *P. furiosus* Lys, mens F3 ikke ble identifisert i de tre andre prokaryote strukturene (avledet fra tabell 11).

**Mucorales.** **[Beregning]** M1 har motivet LLQ, og M2 har L[L/M][D/N] (tabell 12). F2 er upolar i begge gruppene (Leu eller Met), og F3 er polar (Gln, Asp eller Asn) (avledet). For M1 gir strukturell tilordning og sekvensjustering samme resultat i alle 25 modellene ved posisjon 169 og 173 og i 19 av 25 ved 165. For M2 er samsvaret ved 173 lavere (6 av 10). Radier og potensial ble ikke beregnet for modellene, så firefoldsporens størrelse i Mucorales-ferritinene er ukjent. Utsagnene gjelder de foreløpige gruppene M1 og M2, som ikke er det samme som klade I og II (avsnitt I.8).

**Vurdering.** **[Beregning]** De romlige posisjonene lar seg overføre, men resttypene gjør det ikke. Den upolare karakteren ved F2 er det mest gjennomgående trekket, men har unntak i det utvidede settet. Overførbarheten er dermed delvis.

**Gjenstår.** Den reviderte beskrivelsen bør testes på nytt med strukturer som verken er brukt i utviklingen eller i etterprøvingen her. Tilordningsprosedyrene i P2 og P3 bør samordnes, og avviket for 1EUM må avklares. For Mucorales bør det bygges 24-merer og beregnes firefoldsgeometri, og gruppene bør sammenlignes med klade I og II når tilordningene foreligger.

### II.9 Kinetikk: ferroksidasjon og ionetransport

**Ingen kinetikkdata for firefoldskanalen.** **[Forsøk]** Ingen av de publiserte kinetikkdataene i tabell 13 gjelder varianter i firefoldskanalen, og ingen av kildene måler fluks av vann eller protoner gjennom kanalen. Alle de målte størrelsene er ferroksidasjon eller aktivitet (avsnitt I.9).

**Sammenligninger innenfor studier.** Tabell 22 sammenstiller firefoldsradiene med hastighetsopplysningene fra de to studiene som har målt flere proteiner under de samme betingelsene.

**Tabell 22.** Firefoldsradius og ferroksidasjon innenfor samme studie. Radiene gjelder én kanal per struktur (tabell 11).

| Studie og betingelser | Protein | Firefoldsmotiv | R firefold (Å) | Hastighetsopplysning |
|---|---|---|---|---|
| Mubarak et al. 2023; pH 6,2; 20 °C | FTN-1 | LLE | 0,66 | Referanse |
| Mubarak et al. 2023; pH 6,2; 20 °C | FTN-2 | VVE | 1,14 | Om lag ti ganger FTN-1 |
| Bugg et al. 2026a; pH 6,5; 25 °C | HuHF | LLH | 0,86 | (7,9 ± 0,4) × 10⁵ M⁻¹ s⁻¹ |
| Bugg et al. 2026a; pH 6,5; 25 °C | Humant mitokondrieferritin | LLH | 0,48 | (4,4 ± 0,1) × 10⁵ M⁻¹ s⁻¹ |

**[Beregning]** I begge studiene har det langsomste proteinet den trangeste firefoldsporen (avledet). Det gir likevel ikke grunnlag for en sammenheng, av fire grunner:

- Proteinene i hvert par skiller seg også på mange andre posisjoner. I rundormparet gjelder det blant annet trefoldskanalen (posisjon 118, 127 og 130).
- HuHF og humant mitokondrieferritin har identisk firefoldsmotiv. Radiusforskjellen kommer derfor ikke fra motivposisjonene.
- Ifølge Mubarak et al. (2023) har HuHF tilsvarende aktivitet som FTN-2, selv om firefoldsporen er trangere (0,86 mot 1,14 Å). Firefoldsradiene følger altså ikke hastighetene på tvers av proteinene.
- Radiene er statiske verdier for én kanal, og alle unntatt 8CU8 er mindre enn radien til et vannmolekyl.

**[Uavklart]** Dataene verken støtter eller utelukker at firefoldskanalen bidrar til hastighetsforskjellen.

**Hypotesen om utstrømming av protoner og vann.** **[Hypotese]** En bredere firefoldspore i FTN-2 kan lette utstrømmingen av vann eller protoner. **[Litteraturberegning]** Takahashi og Kuyucak (2003) foreslo på grunnlag av elektrostatiske beregninger at firefoldskanalen fungerer som en protonkjede. **[Beregning]** I de statiske modellene øker potensialet med 434–561 mV utover, så et proton som forlater hulrommet, må bevege seg mot høyere potensial. Ingen struktur har en sammenhengende kjede av ordnede vannmolekyler, og den ytre poren er upolar (avsnitt II.3). **[Uavklart]** Ingen av kildene måler protonfrigjøring eller vannfluks, så hypotesen er ikke testet. **[Forsøk]** Endringen i Fe²⁺:O₂-støkiometri fra 2:1 til 4:1 med økende jernbelastning (Mubarak et al. 2023) beskriver oksidasjonskjemien, ikke transport gjennom kanalen.

**Gjenstår.** Variantene FTN-1 L158V/L162V og FTN-2 V158L/V162L bør måles med stoppstrømning under identiske betingelser. Protonfrigjøringen under ferroksidasjon bør måles, for eksempel med pH-stat eller pH-indikator. Vannbesettingen i firefoldskanalen bør undersøkes med molekyldynamikk i begge proteinene.

### Delkonklusjon for firefoldskanalen

FTN-1 og FTN-2 skiller seg ved posisjon 158 og 162 (Leu mot Val) og har den samme Glu166-ringen i den indre enden. Firefoldsporen er trangere i FTN-1 (0,67 Å) enn i FTN-2 (1,16 og 1,56 Å), og polariteten er den samme. Dette er den best støttede sammenhengen mellom motiv og porestørrelse i materialet, men den bygger på statiske modeller og én FTN-1-struktur. Potensialet er mest negativt i den indre enden og øker utover. Det er lite følsomt for protoneringsmodellen, men Glu166 har pKₐ nær forsøks-pH. Ingen struktur viser en sammenhengende vannkjede. De romlige motivposisjonene lar seg overføre til andre ferritiner, men resttypene varierer, og den upolare karakteren ved F2 har unntak. Ingen publiserte data belyser firefoldskanalens rolle i kinetikken.

## Del III – Samlet vurdering

### III.1 Oversikt over funnene

**Tabell 23.** Hovedfunn og evidensstyrke.

| Funn | Grunnlag | Evidensstyrke |
|---|---|---|
| FTN-1 har Asn127/Gln130 og FTN-2 Asp127/Glu130 ved HuHF-posisjon 131/134 | Sekvens og struktur | Etablert |
| Inngangen til trefoldskanalen er bredere i FTN-2 (Gly118) enn i FTN-1 (Glu118) | Geometri i begge FTN-2-modellene og én FTN-1-modell | God støtte i statiske modeller |
| Flaskehalsradius i trefoldskanalen er 0,61 Å i FTN-1 og 0,90 Å i FTN-2 | Geometri; variasjonen mellom modeller av samme protein er like stor | Svak støtte |
| Firefoldsporen er trangere i FTN-1 (Leu158/Leu162) enn i FTN-2 (Val158/Val162), 0,67 mot 1,16 Å | Geometri i begge FTN-2-modellene og én FTN-1-modell | God støtte i statiske modeller |
| Hvilket rundormprotein som har den mest negative trefoldskanalen | Elektrostatikk; svaret avhenger av protoneringsmodellen | Uavklart |
| Samsvar mellom gjennomsnittlig statisk potensial og ferroksidasjonshastighet | FTN-1 er mer negativ enn HuHF under alle åtte betingelser | Ikke påvist |
| Kjemien i trefoldskanalen påvirker ferroksidasjonskinetikken i HuHF | D131N og substitusjoner ved D131/E134 | Eksperimentell støtte, delvis bare fra sammendrag |
| Sammenhengende kjede av ordnede vannmolekyler i firefoldskanalen | Deponerte vannmolekyler i fire strukturer | Ikke observert; en dynamisk kjede er mulig |
| Overførbarhet av motivene til fjernt beslektede ferritiner | Trefold 11 av 15 og firefold 5 av 9 posisjoner; upolar F2 med unntak | Delvis |
| Forklaring på den omtrent tidoble forskjellen i ferroksidasjonshastighet | Statiske beregninger og publiserte data | Ikke etablert |

### III.2 Hvorfor de statiske beregningene ikke forklarer den tidoble forskjellen

De statiske beregningene forklarer ikke at FTN-2 oksiderer Fe²⁺ omtrent ti ganger raskere enn FTN-1. Det er fem grunner til dette.

1. **Elektrostatikken gir ingen robust rangering.** Hvilket rundormprotein som har den mest negative trefoldskanalen, avhenger av protoneringsmodellen. FTN-1 er mer negativ enn HuHF under alle åtte betingelser, selv om HuHF er like rask som FTN-2. Også i firefoldskanalen har det langsomme FTN-1 det mest negative gjennomsnittspotensialet (−390 mV mot −304 og −299 mV for FTN-2).
2. **Modellen utelater sentrale energiledd.** Kontinuummodellen behandler vann som et homogent dielektrisk medium, holder sidekjedene faste og plasserer en prøveladning i et fast felt. Den utelater dermed kostnaden ved delvis dehydrering av Fe²⁺ i en innsnevring som er trangere enn det hydrerte ionet. Den utelater også omorganisering av sidekjedene under passasjen og vekselvirkninger mellom flere ioner i kanalen. Simuleringer av froskeferritin peker mot en dynamisk prosess med flere ioner (Chandramouli et al. 2016). Potensialer på flere hundre millivolt ligger dessuten utenfor området der modellen gir meningsfulle energier.
3. **Geometrien er statisk og usikker.** Alle flaskehalsene i trefoldskanalen er trangere enn det hydrerte ionet, så passasje krever bevegelser som modellene ikke beskriver. Forskjellen i flaskehalsradius er ikke større enn variasjonen mellom modeller av samme protein.
4. **Den målte hastigheten er sammensatt.** Ferroksidasjonshastigheten omfatter innpassasje, binding, reaksjon med O₂ og frigjøring av produktet. Proteinene skiller seg også ved mange posisjoner utenfor kanalene. Varianten N106V påvirker forløpet etter 10 s, selv om Asn106 ikke ligger i kanalveggen. Forfatterne foreslår selv at resten deltar i transporten fra ferroksidasesenteret til hulrommet.
5. **Det eksperimentelle holdepunktet gjelder lokal kjemi.** D131N viser at én karboksylatgruppe i HuHF-kanalen kan fjerne den raske fasen. Den samme substitusjonen har mindre effekt i mitokondrieferritin, som har det samme karboksylatparet. Et gjennomsnittspotensial langs aksen fanger ikke opp slike lokale og kontekstavhengige effekter.

**[Hypotese]** Forskjellene ved trefoldsinngangen, i trefoldsinnsnevringen og i firefoldsporen er fortsatt kandidater. De kan virke gjennom dynamikk, dehydrering eller lokal koordinasjon av Fe²⁺. Det er også mulig at hastighetsforskjellen ligger i trinnene etter innpassasjen. De statiske beregningene etablerer ingen av disse forklaringene.

### III.3 Gjenstående arbeid

1. **Forsøk under identiske betingelser.** Stoppstrømningsmålinger av FTN-1 N127D/Q130E og E118G, FTN-2 D127N/E130Q og G118E og Leu/Val-bytter ved posisjon 158 og 162. Målingene bør kombineres med direkte mål for Fe²⁺-innpassasje som skiller transport fra oksidasjon, og med mål for protonfrigjøring.
2. **Dynamikk.** Molekyldynamikk med eksplisitt vann og ioner, potensial for middelkraft for Fe²⁺ gjennom trefoldskanalen og vannbesetting i firefoldskanalen. Protonoverføring krever en reaktiv metode eller QM/MM.
3. **Protonering.** pKₐ-beregninger med kobling mellom nærliggende karboksylater og med bundet Fe²⁺, både for trefoldsringene (FTN 118, 127, 130 og 131) og for Glu166-ringen. Gruppene som gir pH-følsomheten i FTN-1, må identifiseres.
4. **Strukturgrunnlag.** Flere FTN-1-strukturer og kontroll av tettheten rundt Asn127 og Gln130 i 7USN. Firefoldsgeometrien trenger ekstern kontroll og bør også beregnes for 7A6A.
5. **Motiver.** En skriftlig og låst definisjon av trefoldsposisjonene og en ny uavhengig test av det reviderte firefoldsmotivet. Tilordningsprosedyrene i P2 og P3 bør samordnes, og avvikene for paret i M1 og for F3 i 1EUM må avklares.
6. **Mucorales.** M1 og M2 bør sammenlignes med klade I og II når tilordningene foreligger. Det bør bygges 24-merer, kanalgeometri og potensial bør beregnes, og oligomeriseringen bør testes eksperimentelt.
7. **Litteratur.** Fulltekstene til Levi et al. (1996), Behera og Theil (2014), Takahashi og Kuyucak (2003), Chandramouli et al. (2016, 2019) og Bugg et al. (2026b). Tilleggsmaterialet til Mubarak et al. (2023) og figurene og tilleggsmaterialet til Bugg et al. (2026a). Flere av fulltekstene er åpent tilgjengelige, blant annet i PubMed Central. Et målrettet søk etter funksjonsdata for firefoldskanalen.
8. **Reproduserbarhet.** Installasjon fra `environment.yml` bør testes, og avviket i CAVER-profilen for 3AJO bør avklares.

## Konklusjon

FTN-1 og FTN-2 skiller seg tydelig i kanalene. I trefoldskanalen har FTN-1 Glu118 ved inngangen og amidene Asn127 og Gln130 i innsnevringen, mens FTN-2 har Gly118 og karboksylatene Asp127 og Glu130. I firefoldskanalen har FTN-1 Leu158 og Leu162, mens FTN-2 har Val158 og Val162. De robuste geometriske følgene er en bredere trefoldsinngang og en videre firefoldspore i FTN-2. Forskjellen i flaskehalsradius i trefoldskanalen er usikker. Det statiske kanalpotensialet avhenger sterkt av protoneringsmodellen og følger ikke de rapporterte hastighetene. Motivene er delvis overførbare til andre ferritiner: posisjonene lar seg tilordne, men restkjemien varierer. De publiserte dataene gjelder ferroksidasjon og ikke direkte målt ionetransport. De statiske beregningene forklarer derfor ikke den omtrent tidoble forskjellen i ferroksidasjonshastighet mellom FTN-1 og FTN-2. Kanalforskjellene er kandidater som må testes med dynamiske beregninger og målrettede forsøk.

## Referanser

Referansene er oppført med førsteforfatter og «et al.» når det er mer enn to forfattere.

- Behera og Theil (2014). Moving Fe²⁺ from ferritin ion channels to catalytic OH centers depends on conserved protein cage carboxylates. *Proceedings of the National Academy of Sciences of the USA* 111, 7925–7930. https://doi.org/10.1073/pnas.1318417111
- Bugg et al. (2026a). Impact of the three-fold channel substitution D131N on kinetics of translocation of Fe²⁺ across the protein coat is more severe for human cytosolic H-chain ferritin than for human mitochondrial ferritin. *Dalton Transactions* 55, 6844–6853. https://doi.org/10.1039/d5dt02739j
- Bugg et al. (2026b). Ferritin iron mineralisation: route of Fe³⁺ transfer from the ferroxidase centre to the inner cavity of human H-chain ferritin. *Angewandte Chemie International Edition* 65, e1203843. https://doi.org/10.1002/anie.1203843
- Chandramouli et al. (2016). Electrostatic and structural bases of Fe²⁺ translocation through ferritin channels. *Journal of Biological Chemistry* 291, 25617–25628. https://doi.org/10.1074/jbc.M116.748046
- Chandramouli et al. (2019). Mechanistic insights into metal ions transit through threefold ferritin channel. *Biochimica et Biophysica Acta – General Subjects* 1863, 472–480. https://doi.org/10.1016/j.bbagen.2018.11.010
- Chovancova et al. (2012). CAVER 3.0: a tool for the analysis of transport pathways in dynamic protein structures. *PLoS Computational Biology* 8, e1002708. https://doi.org/10.1371/journal.pcbi.1002708
- Dolinsky et al. (2004). PDB2PQR: an automated pipeline for the setup of Poisson–Boltzmann electrostatics calculations. *Nucleic Acids Research* 32, W665–W667. https://doi.org/10.1093/nar/gkh381
- Jumper et al. (2021). Highly accurate protein structure prediction with AlphaFold. *Nature* 596, 583–589. https://doi.org/10.1038/s41586-021-03819-2
- Jurrus et al. (2018). Improvements to the APBS biomolecular solvation software suite. *Protein Science* 27, 112–128. https://doi.org/10.1002/pro.3280
- Kyte og Doolittle (1982). A simple method for displaying the hydropathic character of a protein. *Journal of Molecular Biology* 157, 105–132. https://doi.org/10.1016/0022-2836(82)90515-0
- Levi et al. (1996). Evidence that residues exposed on the three-fold channels have active roles in the mechanism of ferritin iron incorporation. *Biochemical Journal* 317, 467–473. https://doi.org/10.1042/bj3170467
- Mubarak et al. (2023). Biochemical characterization of *Caenorhabditis elegans* ferritins. *Biochemistry* 62, 1484–1496. https://doi.org/10.1021/acs.biochem.3c00005
- Olsson et al. (2011). PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. *Journal of Chemical Theory and Computation* 7, 525–537. https://doi.org/10.1021/ct100578z
- Sitkoff et al. (1994). Accurate calculation of hydration free energies using macroscopic solvent models. *Journal of Physical Chemistry* 98, 1978–1988. https://doi.org/10.1021/j100058a043
- Takahashi og Kuyucak (2003). Functional properties of threefold and fourfold channels in ferritin deduced from electrostatic calculations. *Biophysical Journal* 84, 2256–2263. https://doi.org/10.1016/S0006-3495(03)75031-0
- UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53, D609–D617. https://doi.org/10.1093/nar/gkae1010
- Varadi et al. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research* 52, D368–D375. https://doi.org/10.1093/nar/gkad1011

## Vedlegg A – Kontroll av tall og referanser, rådata og filstier

### A.1 Tall

**Fremgangsmåte.** Alle tallene i rapporten før dette vedlegget, til sammen 1 295 forekomster medregnet tabellene, ble hentet ut automatisk og sammenlignet med tallene i de fem prosjektdokumentene. 39 ulike verdier finnes ikke som frittstående tall i dokumentene. De er av fire slag:

- avsnitts- og tabellnumre, datoen og årstall i litteraturhenvisningene
- restnumre i FTN-nummerering, for eksempel 114 og 127, som dokumentene skriver sammen med restnavnet (His114, Asp127)
- hydropativerdiene for Val og Leu (4,2 og 3,8) fra Kyte og Doolittle (1982)
- tall som rapporten har regnet ut fra kildeverdiene, og som er merket «avledet»

**Avledede tall.** Alle avledede tall ble regnet ut på nytt fra kildeverdiene, blant annet i tabell 5, 8 og 17, og alle stemte. Kontrollen omfattet radiusforskjellene (0,03, 0,16, 0,29, 0,31, 0,33, 0,40, 0,49, 1,9 og 3,6 Å), volumforholdet 2,3–2,5, potensialforskjellene (19, 178, 219–310, 230, 255, 430, 464 og 2334 mV), bidragene −142 og −53 mV, andelene 79 og 91 %, ioniseringsgraden 56 % (pKₐ 6,1 ved pH 6,2), motivladningene −6, −9 og −6 e per kanal, energien −136 kJ mol⁻¹, hastighetsforholdet 0,56 (4,4/7,9), samsvaret 11 av 15 og antallet 282 filer.

**Tall som finnes i flere kilder.** Der flere dokumenter oppgir samme størrelse, stemmer verdiene overens. Det gjelder potensialtabellen for trefoldskanalen, geometrien og potensialet for firefoldskanalen, flaskehalsradiene 0,61 og 0,90 Å i trefoldskanalen og 0,67 og 1,16 Å i firefoldskanalen, Cα-RMSD 0,62–0,76 Å (avrundet til 0,6–0,8 Å i hovedrapporten), de 13 testene i den avsluttende kjøringen og resultatet 5 av 9 i testen av firefoldsmotivet.

### A.2 Avvik og uklarheter i kildene

1. **Kanal 1 og gjennomsnitt over kanaler.** Verdiene for kanal 1 avviker litt fra gjennomsnittene over de symmetrirelaterte kanalene i alle strukturene, ikke bare i 7USN: 0,59/0,61, 0,91/0,90 og 1,24/1,21 Å i trefoldskanalen og 0,66/0,67 og 1,14/1,16 Å i firefoldskanalen. Rapporten bruker gjennomsnittene, unntatt i sammenligningen med CAVER, som gjelder kanal 1 (avsnitt I.2).
2. **Paret i M1.** Hovedrapporten og P3 beskriver paret ved 131/134 i M1 som Asp/Asp. Motivstrengen HDDE[S/A/G/K] tilsier derimot Asp131 og Glu134, og i tillegg Asp122. Avviket er ikke avklart (avsnitt I.8).
3. **F3 i 1EUM.** P2 tilordner Glu157 til F3 med bare kontroll (b) bestått, mens motivstrengen i P3 har «-» i samme posisjon (EF-). Avviket er ikke avklart (avsnitt II.8).
4. **Regelen om upolar F2.** Ifølge P2 er F2 alltid upolar. I det bredere materialet i P3 har likevel soyabønne (3A68) His og *T. maritima* (1VLG) Gln i denne posisjonen (tabell 21).
5. **Notasjon for Mucorales.** Kildene skriver firefoldsmotivene for Mucorales som «L-L-Q» og «L-[L/M]-[D/N]», med bindestrek som skilletegn. Ellers betyr «-» at posisjonen ikke er identifisert. Rapporten skriver derfor LLQ og L[L/M][D/N].
6. **FTN-2-modellen i P0.** P0 oppgir ikke hvilken FTN-2-modell potensialtabellen for trefoldskanalen bygger på.
7. **Firefoldsradius og hastighet.** Ifølge P3 følger radiene i firefoldskanalen en annen rangering enn hastighetene. Innenfor hver studie har likevel det langsomste proteinet den trangeste firefoldsporen.

### A.3 Referanser

**Fremgangsmåte.** Forfattere, tittel, tidsskrift, årgang, sider og DOI ble kontrollert med nettsøk mot PubMed, forlagenes sider og RCSB PDB. 14 av de 17 referansene ble søkt opp enkeltvis. Chovancova et al. (2012), Kyte og Doolittle (1982) og Jumper et al. (2021) er standardreferanser for programmer og skalaer og ble ikke søkt opp enkeltvis. Crossref-API-et (api.crossref.org) og PubMed Central (pmc.ncbi.nlm.nih.gov) var ikke tilgjengelige fra arbeidsmiljøet. Fulltekstene som bare var tilgjengelige der, blant annet Levi et al. (1996), ble derfor ikke kontrollert, og opplysningene fra disse kildene bygger på sammendragene.

**Resultat.**

- Alle de 14 referansene som ble søkt opp, ble funnet med samsvarende år, tidsskrift, årgang og sider.
- DOI-en 10.1002/anie.1203843 for Bugg et al. (2026b) ser uvanlig ut, men stemmer med PubMed-oppføringen (artikkelnummer e1203843).
- Mubarak et al. (2023) er primærpublikasjonen for 7USN og 7URH. Bugg et al. (2026a) har deponert strukturene 9I1C (HuHF), 9I1E (HuHF D131N) og 9I1D (humant mitokondrieferritin D131N).
- Sammendraget til Levi et al. (1996) oppgir ikke hvilke rester som ble satt inn ved D131 og E134. Registreringen D131A/E134A i prosjektets kinetikktabell er derfor ikke bekreftet.

**Opplysninger som ble lagt til fra sammendragene.**

- Levi et al. (1996): Substitusjonene ved D131/E134 halverte omtrent både ferroksidaseaktiviteten og jernopptaket. Substitusjoner av His118 og Cys130 reduserte terbiumbindingen og jerninkorporeringen, og trefoldskanalene er hovedveien for jern inn i hulrommet.
- Mubarak et al. (2023): Forfatternes forklaring er presisert til bredere inngang og mer markert ladningsgradient. Asn106 foreslås å delta i transporten fra ferroksidasesenteret til hulrommet.
- Behera og Theil (2014): De målte størrelsene er dannelse og nedbrytning av det diferriske peroksomellomproduktet og mineralakkumulering. E57 og E136 ligger mellom kanalkarboksylatene og enzymsetene.
- Bugg et al. (2026a): D131N forstyrrer metallbindingen i HuHF og har mindre effekt i mitokondrieferritin.
- Bugg et al. (2026b): HuHF E61A svekker overføringen av Fe³⁺ fra ferroksidasesenteret og mineraliseringen, fulgt med tidsoppløst krystallografi.
- Takahashi og Kuyucak (2003): Trefoldskanalen skiller mellom en- og toverdige ioner, og firefoldskanalen er foreslått som protonkjede.
- Chandramouli et al. (2016): Studien kombinerer molekyldynamikk, mutagenese og kinetikk, og trefoldskanalen beskrives som den eneste jerngjennomtrengelige kanalen i virveldyrferritiner.
- Chandramouli et al. (2019): Ledning krever to Fe²⁺-ioner i kanalen, og E130 kan virke som selektivitetsport.

**Ikke kontrollert.** Fulltekst, figurer og tilleggsmateriale for kildene der bare sammendraget er gjennomgått (tabell 2), og hvilke størrelser Chandramouli et al. (2016) målte. HOLE og MOLE er bare nevnt som mulige tilleggsmetoder og står derfor ikke i referanselisten.

### A.4 Rådata, filstier og kontroller

Oversikten bygger på filstiene og kontrollene som er beskrevet i P0–P3 og hovedrapporten. Filene ligger i prosjektets arbeidsmappe og ikke i dette repoet, så innholdet er ikke kontrollert direkte.

**Inngangsdata.** Arbeidsflyten laster ned strukturfilene (.cif) fra PDB og sekvensene (.fasta) fra UniProt. Mellomresultater og resultater lagres blant annet som PQR-filer (.pqr), komprimerte datafiler (.gz) og CSV-tabeller (.csv).

**Tabell A1.** Sentrale filer og skript i arbeidsmappen.

| Fil eller mappe | Innhold | Kilde |
|---|---|---|
| `scripts/run_pipeline.py`, `config/`, `tests/`, `environment.yml` | Arbeidsflyten, innstillinger, tester og programmiljø | P1 |
| `data/literature/literature_evidence.csv` | Litteraturpåstander med evidensgrunnlag | Hovedrapporten |
| `results/kinetics/kinetics_evidence.csv` | Kinetikkdata, manuelt sammenstilt fra litteraturen | P1 |
| `results/electrostatics/profiles/*__p0_*` | Potensialet i punkter langs trefoldsaksen for de åtte P0-tilfellene | P0 |
| `results/figures/fig11_p0_potential_curves.png` | Potensialkurver for trefoldskanalen | P0 |
| `potential_extrema_all_cases.csv`, `sensitivity_summary.csv` | Ekstremverdier for potensialet og følsomhetsanalyse, regenerert med P0-tilfellene | P1 |
| `results/electrostatics/validation/3AJO_baseline_boundary_{mdh,sdh}.csv` | Separat kontroll av randbetingelsene | P1 |
| `scripts/09_caver.py`, `results/geometry/caver/caver_summary.csv`, `caver_profiles.csv` | CAVER-analysen av trefoldskanalen | P1 |
| `scripts/11_fourfold.py`, `results/fourfold/`, `results/figures/fig12_fourfold.png` | Geometri, potensial og motiv for firefoldskanalen | P2 |
| `scripts/12_cross_species.py`, `scripts/13_motif_rate_table.py`, `results/cross_species/` | Motivsøket på tvers av ferritiner | P3 |
| `results/kinetics/motif_aperture_rate.csv`, `results/figures/fig13_cross_species_apertures.png` | Motiv, poreåpning og hastighet | P3 |

`kinetics_evidence.csv` og de to filene for randbetingelsene lages utenfor arbeidsflyten og gjenskapes derfor ikke ved en ny kjøring.

**Tabell A2.** Kontroller av arbeidsflyt, tall og referanser.

| Kontroll | Omfang | Resultat | Kilde |
|---|---|---|---|
| Første kjøring fra tom mappe | Hele arbeidsflyten | Stoppet fordi `results/figures/` manglet; feilen ble rettet | P1 |
| Andre kjøring fra tom mappe | Trinn 00–07, 09 og 10 | Avslutningskode 0; 12 tester bestod, og 187 filer var identiske | P1 |
| Avsluttende kjøring etter P2 og P3 | Alle trinn, også 11–13 | 13 tester bestod, og 281 av 282 filer var identiske. `caver_profiles.csv` avvek med ett punkt (726 mot 725) og høyst 0,13 Å | P1 |
| Ekstern geometrikontroll | CAVER 3.0.3, kanal 1 i trefoldskanalen | Profilene har RMSD 0,13–0,17 Å, og rangeringen er den samme | P1 |
| Tall mot kildedokumentene | 1 295 tallforekomster | 39 verdier uten direkte treff, alle forklart (A.1) | Denne rapporten |
| Avledede tall | Alle tall merket «avledet» | Alle stemte ved ny utregning (A.1) | Denne rapporten |
| Referanser | 17 referanser, 14 søkt opp enkeltvis | Alle de 14 ble bekreftet (A.3) | Denne rapporten |

Sammenligningene av kjøringene omfattet filtypene .csv, .gz, .pqr, .fasta og .cif. Figurer og logger inngikk ikke, og installasjon fra `environment.yml` ble ikke testet.
