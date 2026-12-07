"""Zgjedh zgjidhjen më të mirë të VLEFSHME për çdo instancë nga të gjitha ekzekutimet e GitHub Actions
dhe krijon skedarët e dorëzimit për optimize.esa.int."""
import glob, json, subprocess, os
names = {"easy": "small", "medium": "medium", "hard": "large"}
os.makedirs("best", exist_ok=True)
lines = []
for inst in ["easy", "medium", "hard"]:
    cands = glob.glob(f"results/**/best_{inst}_*.json", recursive=True) + [f"solutions/{inst}.json"]
    best = None
    for c in cands:
        if not os.path.exists(c): continue
        # check.cpp lexon vetëm JSON kompakt ("x":[...]) — shkruaj një kopje kompakte para kontrollit
        try: xx = json.load(open(c))["x"]
        except Exception: continue
        tmp = f"best/_tmp_{inst}.json"; open(tmp, "w").write(json.dumps({"x": xx}, separators=(",", ":")))
        r = subprocess.run(["./check", f"problems/{inst}.kttsp", tmp], capture_output=True, text=True).stdout.split()
        if r and r[0] == "VALID" and (best is None or float(r[1]) < best[0]):
            best = (float(r[1]), c)
    if best is None: continue
    x = json.load(open(best[1]))["x"]; N = (len(x) + 2) // 3
    x = [float(v) for v in x[:2 * (N - 1)]] + [int(round(v)) for v in x[2 * (N - 1):]]
    json.dump({"instance": inst, "objective_days": best[0], "x": x}, open(f"best/{inst}.json", "w"))
    json.dump([{"challenge": "spoc-4-keplerian-tomato-traveling-salesperson", "problem": names[inst], "decisionVector": x}],
              open(f"best/submission_{inst}.json", "w"))
    lines.append(f"{inst}: {best[0]:.3f} ditë  (nga {best[1]})")
open("best/PERMBLEDHJE.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
