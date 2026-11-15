"""verify.py — vlerësues i pavarur i një zgjidhjeje KTTSP.

Kontrollon të gjitha kushtet e README zyrtar:
  * x ka 3N-2 vlera, π është permutacion i 0..N-1
  * t_1 ≥ t0, tof_i ≥ Δt_min, t_i + tof_i ≤ t_{i+1}, mbërritja finale ≤ t_max
  * ΔV_i ≤ ΔV_max për të gjitha përveç ≤ E manovrave, të cilat duhet ≤ ΔV_exc
Për ΔV përdor zgjidhësin C++ (port i pykep), POR e vërteton çdo hark në mënyrë të pavarur:
v1 i Lambert propagohet me variabla universale (kepler_check.py) dhe duhet të arrijë pozicionin
e domates j; ΔV rillogaritet nga shpejtësia e propaguar në mbërritje.

Përdorimi: python3 verify.py instance.kttsp solution.json
"""
import json, subprocess, sys, os, tempfile
import numpy as np
from kepler_check import propagate, eph

inst, solf = sys.argv[1], sys.argv[2]
rows, hdr = [], None
for line in open(inst):
    if not line.strip() or line[0] == 'c': continue
    if line[0] == 'p': hdr = [float(v) for v in line.split()[2:]]; continue
    rows.append([float(v) for v in line.split()])
t0, tmin, tmax, dvmax, dvexc, E = hdr
N = len(rows)
x = json.load(open(solf))["x"]
ok = True
def fail(msg):
    global ok; ok = False; print("  ✗", msg)

if len(x) != 3 * N - 2: fail(f"gjatësia {len(x)} ≠ 3N-2 = {3*N-2}")
L = N - 1
t = np.array(x[:L]); tof = np.array(x[L:2 * L]); pi = [int(round(v)) for v in x[2 * L:]]
if sorted(pi) != list(range(N)): fail("π nuk është permutacion")
if t[0] < t0 - 1e-12: fail("t_1 < t0")
if (tof < tmin - 1e-12).any(): fail(f"tof < Δt_min në {np.where(tof < tmin)[0]}")
if (t[:-1] + tof[:-1] > t[1:] + 1e-12).any(): fail("nisje para mbërritjes")
f_obj = t[-1] + tof[-1]
if f_obj > tmax: fail("tejkalon t_max")

with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
    fh.write(" ".join(repr(v) for v in x)); xf = fh.name
here = os.path.dirname(os.path.abspath(__file__))
out = subprocess.run([os.path.join(here, "evaluate"), inst, xf], capture_output=True, text=True, check=True).stdout
os.unlink(xf)
dvs, dv_ind, perr = [], [], []
for line in out.split("\n"):
    if not line.strip(): continue
    a, b, td, tf, dv, *v1 = line.split(); a, b = int(a), int(b)
    td, tf, dv = float(td), float(tf), float(dv); v1 = np.array(v1, float)
    ri, vi = eph(rows[a], td); rj, vj = eph(rows[b], td + tf)
    r2, v2 = propagate(ri, v1, tf * 86400.0)
    perr.append(np.linalg.norm(r2 - rj))
    dv_ind.append(np.linalg.norm(v1 - vi) + np.linalg.norm(v2 - vj))
    dvs.append(dv)
dvs = np.array(dvs); dv_ind = np.array(dv_ind); perr = np.array(perr)
n_exc = int((dvs > dvmax).sum())
if (dvs > dvexc).any(): fail("ΔV > ΔV_exc")
if n_exc > E: fail(f"{n_exc} manovra exception > {E}")
if perr.max() > 100.0: fail(f"harku Lambert nuk arrin objektivin (gabim {perr.max():.1f} m)")
print(f"instanca: {os.path.basename(inst)}  N={N}")
print(f"objektivi f = {f_obj:.6f} ditë   (t_max = {tmax})")
print(f"ΔV maks (normale) = {dvs[dvs <= dvmax].max():.3f} m/s  | exceptions = {n_exc}/{int(E)}  ΔV = {np.round(np.sort(dvs[dvs > dvmax]), 1).tolist()}")
print(f"kontroll i pavarur: gabim pozicioni maks = {perr.max():.3e} m, |ΔV_C++ − ΔV_pavarur| maks = {np.abs(dvs - dv_ind).max():.3e} m/s")
print("VLEFSHME ✓" if ok else "E PAVLEFSHME ✗")
sys.exit(0 if ok else 1)
