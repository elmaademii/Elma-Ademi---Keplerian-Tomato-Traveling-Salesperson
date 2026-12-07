"""polish.py — përmirëson zgjidhjet më të mira (best/<inst>.json) pas pick_best.py:
  1) rikohëzim ekzakt FIFO me DP mbi exceptions (sdp, nper=300, ΔV ≤ 99.99 / 599.9)
  2) Or-opt: zhvendos domatet e "ngelura" në pozicione më të mira (oropt)
  3) rioptimizim i grupit të fundit (orbita e ulët) me beam search (tailbeam)
Mban vetëm ndryshimet që kontrolli zyrtar (check) i pranon si VALID dhe më të mira.
Përdorimi: python3 polish.py MINUTA_PËR_INSTANCË"""
import json, subprocess, sys, time, os
names = {"easy": "small", "medium": "medium", "hard": "large"}
N = {"easy": 49, "medium": 181, "hard": 1051}
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 60
os.makedirs("polish", exist_ok=True)

def score(f, inst):
    r = subprocess.run(["./check", f"problems/{inst}.kttsp", f], capture_output=True, text=True).stdout.split()
    return float(r[1]) if r and r[0] == "VALID" else None

def compact(src, dst):
    x = json.load(open(src))["x"]
    open(dst, "w").write(json.dumps({"x": x}, separators=(",", ":")))

def route(f, n):
    x = json.load(open(f))["x"]; return [int(round(v)) for v in x[2 * (n - 1):]], x

def run(cmd, secs):
    # fshi daljet e vjetra që të mos përzihen ndërmjet hapave/instancave
    for f in ("polish/sdp.json", "polish/or.json", "polish/tb.json"):
        if f in cmd and os.path.exists(f): os.remove(f)
    try: subprocess.run(cmd, timeout=max(30, secs), capture_output=True)
    except subprocess.TimeoutExpired: pass

lines = []
for inst in ["medium", "hard"]:
    if not os.path.exists(f"best/{inst}.json"): continue
    n = N[inst]; end = time.time() + budget * 60
    cur = f"polish/{inst}_cur.json"; compact(f"best/{inst}.json", cur)
    best = score(cur, inst); start = best
    print(f"[{inst}] fillimi {best:.4f}", flush=True)
    def accept(f, tag):
        global best
        s = score(f, inst)
        if s is not None and s < best - 1e-6:
            print(f"[{inst}] {tag}: {best:.4f} -> {s:.4f}", flush=True); best = s; compact(f, cur); return True
        print(f"[{inst}] {tag}: pa përmirësim ({s})", flush=True); return False
    it = 0
    while time.time() < end - 120 and it < 6:
        it += 1
        # 1) rikohëzim sdp
        r, _ = route(cur, n); open("polish/s.txt", "w").write("C " + " ".join(map(str, r)) + "\n")
        run(["./sdp", f"problems/{inst}.kttsp", "polish/s.txt", "polish/sdp.json", "0", "300", "99.99", "599.9", "15"], min(1800, end - time.time()))
        if os.path.exists("polish/sdp.json"): accept("polish/sdp.json", f"sdp#{it}")
        # 2) oropt
        left = end - time.time() - 60
        if left > 120:
            run(["./oropt", f"problems/{inst}.kttsp", cur, "polish/or.json", "60" if inst == "hard" else "120", "0.1", "30", str(int(left * 0.6))], left * 0.6 + 120)
            if os.path.exists("polish/or.json"): accept("polish/or.json", f"oropt#{it}")
        # 3) tailbeam mbi grupin e fundit (orbita tjetër)
        left = end - time.time() - 60
        if left > 120:
            r, _ = route(cur, n)
            A = [float(l.split()[0]) for l in open(f"problems/{inst}.kttsp") if l.strip() and l[0] not in "cp"]
            k = n - 1; lastL = A[r[-1]] < 1e7
            while k > 0 and (A[r[k]] < 1e7) == lastL: k -= 1
            run(["./tailbeam", f"problems/{inst}.kttsp", cur, "polish/tb.json", str(k), "40", "8", "60" if inst == "hard" else "120", "1", "0", "2.0"], left)
            if os.path.exists("polish/tb.json"): accept("polish/tb.json", f"tailbeam#{it}")
        if best >= start - 1e-6 and it >= 2: break
        start = best
    x = json.load(open(cur))["x"]; L = n - 1
    x = [float(v) for v in x[:2 * L]] + [int(round(v)) for v in x[2 * L:]]
    json.dump({"instance": inst, "objective_days": best, "x": x}, open(f"best/{inst}.json", "w"))
    json.dump([{"challenge": "spoc-4-keplerian-tomato-traveling-salesperson", "problem": names[inst], "decisionVector": x}],
              open(f"best/submission_{inst}.json", "w"))
    lines.append(f"{inst}: {best:.3f} ditë pas polish.py")
open("best/PERMBLEDHJE.txt", "a").write("\n".join(lines) + "\n")
print("\n".join(lines))
