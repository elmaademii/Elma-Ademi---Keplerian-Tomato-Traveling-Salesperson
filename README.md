# Keplerian Tomato Traveling Salesperson (ESA SpOC 4)

**Studentja:** Elma Ademi  
**Lënda:** Dizajni dhe Analiza e Algoritmeve  
**Sfida:** [SpOC 4: Keplerian Tomato Traveling Salesperson](https://optimise.esa.int/challenge/spoc-4-keplerian-tomato-traveling-salesperson/About), Agjencia Evropiane e Hapësirës (ESA)

## Problemi

Një anije kozmike duhet të mbledhë N domate që rrotullohen në orbita Kepleriane rreth Hënës, në kohën totale më të shkurtër të mundshme. Çdo transferim nga një domate te tjetra llogaritet me problemin e Lambert-it dhe duhet të kushtojë ΔV ≤ 100 m/s. Lejohen vetëm 5 manovra deri në 600 m/s. Është një TSP që varet nga koha, pra NP-i vështirë.

## Rezultatet

| Instanca | Domate (N) | Koha e misionit | Vlefshmëria |
| --- | --- | --- | --- |
| easy | 49 | **122.66 ditë** | ✓ |
| medium | 181 | **176.73 ditë** | ✓ |
| hard | 1051 | **356.50 ditë** | ✓ |

Për krahasim, sipas rezultateve të publikuara në [arXiv 2608.14354](https://arxiv.org/html/2608.14354), në instancën hard vendi i 1-rë kishte 337.65 ditë dhe i 3-ti 393.23 ditë.

## Algoritmi

1. **Zgjidhësi Lambert (Izzo 2015):** port në C++ i `pykep::lambert_problem`. Llogarit ΔV njësoj si `compute_transfer` zyrtar.
2. **Earliest-Arrival (EA):** për dy domate dhe një kohë nisjeje, gjen mbërritjen më të hershme të mundshme. Skanon rrjetën (koha e nisjes, koha e fluturimit) sipas kohës së mbërritjes dhe ndalet te zgjidhja e parë e vlefshme.
3. **Lema FIFO:** meqë anija mund të presë te çdo domate, për një renditje të dhënë mbërritja më e hershme në çdo hap jep kohët optimale. Kështu kërkimi bëhet vetëm mbi renditjet.
4. **Beam Search:** ndërton renditjen hap pas hapi dhe ruan B gjendjet më të mira. Kandidatët zgjidhen sipas inklinimit dhe fazës orbitale.
5. **Programim Dinamik:** për renditjen e gjetur, vendos në mënyrë optimale se ku përdoren 5 manovrat e shtrenjta.

## Kompleksiteti (Big O)

| | Kompleksiteti |
| --- | --- |
| Ky algoritëm | O(N·B·w·C_EA + B·N²), ose O(N·B·w·C_EA) me tregues inkrementalë, pra linear në N |
| Kufiri i poshtëm | Ω(N), sepse duhet të lexohet hyrja |
| Held–Karp (ekzakt) | O(2^N·N²), rreth 10¹⁸ operacione për N = 49 |
| Forcë brutale | O(N!·N) |

Këtu B = gjerësia e beam, w = kandidatë për gjendje dhe C_EA = kostoja e një thirrjeje EA (konstante në N).

### Rasti më i mirë, mesatar dhe më i keq

Kostoja e EA varet nga K, numri i rreshtave që skanon derisa gjen transferimin (≈ K²/2 llogaritje Lambert).

| Rasti | Kur ndodh | Totali |
| --- | --- | --- |
| Më i miri (Ω) | transferimi gjendet menjëherë, K = 1 | Θ(N·B·w·R + B·N²) |
| Mesatar (Θ) | K = kohëzgjatja mesatare e harkut / h | Θ(N·B·w·E[K²]·R̄ + B·N²) |
| Më i keqi (O) | skanohet gjithë horizonti, K = K_max | O(N·B·w·K_max²·R + B·N² log N) |

Matjet në zgjidhjet reale (`python3 analiza_kompleksitetit.py`):

| Instanca | N | Harku mesatar | Më i miri (pika/EA) | Mesatar (pika/EA) | Më i keqi (pika/EA) |
| --- | --- | --- | --- | --- | --- |
| easy | 49 | 2.56 ditë | 1 | 6 617 | 51 milionë |
| medium | 181 | 0.98 ditë | 1 | 1 525 | 51 milionë |
| hard | 1051 | 0.34 ditë | 1 | 369 | 51 milionë |

Rasti mesatar është 10⁴–10⁵ herë më i lirë se rasti më i keq. Kostoja mesatare për hap nuk rritet me N, pra totali mesatar është linear në N. Rasti mesatar është empirik, i matur mbi instancat e sfidës.

## Skedarët (dosja `kttsp/`)

| Skedari | Roli |
| --- | --- |
| `kttsp.hpp` | Efemeridat Kepleriane dhe zgjidhësi Lambert |
| `solver.cpp` | Algoritmi: EA, Beam Search, Programim Dinamik |
| `evaluate.cpp`, `verify.py`, `kepler_check.py` | Vlerësues i pavarur i zgjidhjeve |
| `test_lambert.cpp` | Testi i zgjidhësit Lambert |
| `analiza_kompleksitetit.py` | Mat rastin më të mirë, mesatar dhe më të keq të kompleksitetit |
| `make_submission.py` | Krijon JSON për dorëzim në optimise.esa.int |
| `problems/` | Instancat zyrtare (easy, medium, hard) |
| `solutions/` | Zgjidhjet më të mira |
| `utils_users.py` | Kodi zyrtar i ESA (kërkon pykep 2.x) |

## Si ekzekutohet

```bash
cd kttsp
g++ -O3 -march=native -std=c++17 -pthread -o solver solver.cpp
g++ -O2 -std=c++17 -o evaluate evaluate.cpp

# ./solver instanca dalja B w n_per plan threads lambda G pragu_gradë
./solver problems/easy.kttsp   easy.json   40 6 60 0 2 2.0 2 4.0
./solver problems/medium.kttsp medium.json 80 6 60 0 2 1.0 2 4.0
./solver problems/hard.kttsp   hard.json   24 6 60 0 2 0.5 2 4.0

# verifikimi
python3 verify.py problems/easy.kttsp solutions/easy.json
```

Parametrat:

- `B`: gjerësia e beam.
- `w`: kandidatë për gjendje.
- `n_per`: pika të rrjetës për periudhë orbitale.
- `plan`: 0 për inklinim në rritje, 1 për inklinim në zbritje.
- `lambda`: penalizim (në ditë) për çdo domate të lënë pas.
- `G` dhe pragu: grupet e inklinimit që shihen njëkohësisht.

## Verifikimi

`verify.py` kontrollon të gjitha kushtet e sfidës:

- permutacionin e domateve;
- renditjen e kohëve;
- kufijtë e ΔV;
- numrin e manovrave të shtrenjta.

Çdo hark kontrollohet edhe me propagim të pavarur Keplerian: gabimi i pozicionit del nën 1 cm.

Rezerva e sigurisë: ΔV ≤ 99.5 m/s për manovrat normale dhe ≤ 599 m/s për manovrat e shtrenjta. Si në pykep 2, elementi i 6-të i çdo orbite lexohet si anomali mesatare.

Verifikimi me kodin zyrtar (pykep 2.x):

```python
import json
from utils_users import TomatoProblem
p = TomatoProblem("problems/easy.kttsp")
x = json.load(open("solutions/easy.json"))["x"]
N = (len(x) + 2) // 3; L = N - 1
dv = [p.compute_transfer(int(x[2*L+k]), int(x[2*L+k+1]), x[k], x[L+k]) for k in range(L)]
print("ΔV maks normal:", max(d for d in dv if d <= 100), "| exceptions:", sum(d > 100 for d in dv), "| f =", x[L-1] + x[2*L-1])
```

## Vizualizimi 3D

`kttsp_3d.html` tregon misionin në 3D: Hënën, orbitat, domatet që lëvizin dhe trajektoren e anijes, të llogaritura nga zgjidhjet në `kttsp/solutions/`. Shkarkojeni dhe hapeni në shfletues (kërkon internet).

## Referenca

- ESA Advanced Concepts Team: [esa/SpOC4](https://github.com/esa/SpOC4)
- D. Izzo, *Revisiting Lambert's problem*, Celestial Mechanics and Dynamical Astronomy 121 (2015)
- [pykep](https://esa.github.io/pykep/)
- M. Bannach, G. Acciarini, D. Izzo, *On the Keplerian TSP and VRP*, IAC 2024
