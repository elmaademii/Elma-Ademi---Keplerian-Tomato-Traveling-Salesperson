# KTTSP — Keplerian Tomato Traveling Salesperson (ESA SpOC 4)

Projekt për lëndën **Dizajni dhe Analiza e Algoritmeve**.

## Skedarët

| Skedari | Çfarë bën |
| --- | --- |
| `kttsp.hpp` | Fizika: efemerida Kepleriane + zgjidhësi Lambert i Izzo (port i pykep 2), `transfer()` = `compute_transfer` zyrtar |
| `solver.cpp` | Algoritmi: Earliest-Arrival, Beam Search me dritare, DP për exceptions |
| `evaluate.cpp` | Llogarit ΔV të çdo harku të një zgjidhjeje |
| `verify.py` + `kepler_check.py` | Vlerësues i pavarur (propagim me variabla universale) |
| `test_lambert.cpp` | Test i zgjidhësit Lambert |
| `make_submission.py` | Krijon skedarin JSON për dorëzim në optimise.esa.int |
| `solutions/*.json` | Zgjidhjet më të mira (easy, medium, hard) |

## Kompilimi

```bash
g++ -O3 -march=native -std=c++17 -pthread -o solver solver.cpp
g++ -O2 -std=c++17 -o evaluate evaluate.cpp
```

## Ekzekutimi

```bash
# ./solver instanca.kttsp dalja.json B w n_per plan threads lambda G pragu_grupit_gradë
./solver problems/easy.kttsp   easy.json   40 6 60 0 2 2.0 2 4.0
./solver problems/medium.kttsp medium.json 20 6 60 0 2 1.0 2 4.0
./solver problems/hard.kttsp   hard.json   24 6 60 0 2 0.5 2 4.0

python3 verify.py problems/easy.kttsp easy.json
```

Parametrat: `B` = gjerësia e beam, `w` = kandidatë për gjendje, `n_per` = pika rrjete për periudhë,
`plan` = 0 (inklinimi në rritje) ose 1 (në zbritje), `lambda` = penalizim në ditë për çdo domate të lënë pas,
`G` = sa grupe inklinimi shihen njëkohësisht, pragu = gjerësia e grupit në gradë.

## Verifikim me kodin zyrtar (pykep 2.x)

```python
import json, numpy as np
from utils_users import TomatoProblem
p = TomatoProblem("problems/easy.kttsp")
x = json.load(open("solutions/easy.json"))["x"]
N = (len(x) + 2) // 3; L = N - 1
dv = [p.compute_transfer(int(x[2*L+k]), int(x[2*L+k+1]), x[k], x[L+k]) for k in range(L)]
print(max(d for d in dv if d <= 100), sum(d > 100 for d in dv), x[L-1] + x[2*L-1])
```

Shënim: si në pykep 2 (`planet.keplerian`), elementi i 6-të i çdo rreshti trajtohet si **anomali mesatare**.
ΔV mbahet me rezervë 0.5 m/s nën 100 m/s dhe 1 m/s nën 600 m/s.
