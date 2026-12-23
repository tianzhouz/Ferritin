# Poengtabell

Poengene i `forskningsretninger.md` (kapittel 3 og 4) ligger her som data, slik at de kan rettes og tabellen lages på nytt.

| Fil | Innhold |
|---|---|
| `forslag.tsv` | Ett forslag per rad (53). Kolonner: `id`, `spor`, `tittel`, `fase`, `D`, `M`, `R`, `T`, `V`, `avh` (avhengigheter) |
| `lag_oversikt.py` | Regner G og P og skriver oversiktstabellen (Tabell 7 i kapittel 4) som markdown |
| `sjekk_kort.py` | Sjekker at poengene i forslagskortene i kapittel 6 stemmer med `forslag.tsv` |

**Kolonnene.** D er data og materiale, M metode, R ressurser og tid, og T tolkbarhet (alle 1–7, høyere er lettere). V er verdi (1–7). G er gjennomsnittet av D, M, R og T, avrundet opp ved x,5, og den uavrundede verdien står i parentes. P er avrundet G × V (1–49). Skalaene og ankerpunktene står i Tabell 4 i `forskningsretninger.md`, og fasene er 0 (dag 0–14 uten GPU og lab), 1 (uke 2–8), 2 (måneder med porter) og 3 (høy risiko).

**Poengene er skjønn og ikke målinger.** Regn med ±1 på hver delskår, og bruk rangeringen etter P som en pekepinn for rekkefølgen. Hvordan poengene endres når forutsetningene endres (ingen lab-partner, stoppstrøm internt, ingen GPU), står i Tabell 5.

**Slik retter du et poeng.** Endre raden i `forslag.tsv`, lag tabellen på nytt, lim den inn i kapittel 4, og kjør sjekken. Sjekken viser hvilke kort som må rettes.

```bash
python3 -I poengtabell/lag_oversikt.py oversikt.md poengtabell/forslag.tsv
python3 -I poengtabell/sjekk_kort.py poengtabell/forslag.tsv forskningsretninger.md
```

Skriptene bruker bare standardbiblioteket i Python 3. Første kommando skriver `oversikt.md` i arbeidsmappen, og den andre skriver antall kort og eventuelle avvik.
