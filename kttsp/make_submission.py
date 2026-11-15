"""Krijon skedarin e dorëzimit për optimise.esa.int nga zgjidhjet në solutions/.
Përdor submission_helper zyrtar nëse gjendet (https://api.optimize.esa.int/data/tools/submission_helper.py),
përndryshe shkruan formatin e njëjtë drejtpërdrejt."""
import json, sys

CHALLENGE = "spoc-4-keplerian-tomato-traveling-salesperson"
# Emrat e problemeve në platformë: kontrolloni faqen e sfidës (README zyrtar përmend small/medium/large)
NAMES = {"easy": "small", "medium": "medium", "hard": "large"}

for inst in sys.argv[1:] or ["easy", "medium", "hard"]:
    x = json.load(open(f"solutions/{inst}.json"))["x"]
    N = (len(x) + 2) // 3
    x = [float(v) for v in x[:2 * (N - 1)]] + [int(v) for v in x[2 * (N - 1):]]
    out = f"submission_{inst}.json"
    try:
        from submission_helper import create_submission
        create_submission(CHALLENGE, NAMES[inst], x, out, f"kttsp-{inst}", "Beam search + earliest arrival + DP")
    except ImportError:
        json.dump([{"challenge": CHALLENGE, "problem": NAMES[inst], "decisionVector": x}], open(out, "w"))
    print("shkruar", out)
