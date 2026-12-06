"""analiza_kompleksitetit.py — matje empirike e rastit më të mirë, mesatar dhe më të keq të EA.

Kostoja e algoritmit varet nga K: numri i rreshtave diagonalë që Earliest-Arrival (EA) skanon
derisa gjen transferimin e parë të vlefshëm. Një thirrje EA provon rreth K²/2 transferime Lambert.

  * rasti më i mirë : K = 1                               (transferimi gjendet menjëherë)
  * rasti mesatar   : K = (mbërritja − gatishmëria) / h   (matur në çdo hark të zgjidhjes)
  * rasti më i keq  : K_max = H · n_per / P_min            (skanohet gjithë horizonti H)

ku h = min(P_i, P_j) / n_per është hapi i rrjetës dhe P periudha orbitale.

Përdorimi:  python3 analiza_kompleksitetit.py   (nga dosja kttsp, pas zgjidhjeve në solutions/)
"""
import json
import numpy as np

MU = 4.904869500000000e12   # MU_MOON [m^3/s^2]
N_PER = 60                  # pika rrjete për periudhë (si në solver.cpp)
H = 40.0                    # horizonti maksimal i EA [ditë] (si në solver.cpp)


def periudha(a):
    """Periudha orbitale në ditë për gjysmëboshtin a [m]."""
    return 2 * np.pi * np.sqrt(a**3 / MU) / 86400


def analizo(inst):
    rows = [[float(v) for v in l.split()] for l in open(f"problems/{inst}.kttsp")
            if l.strip() and l[0] not in "cp"]
    x = json.load(open(f"solutions/{inst}.json"))["x"]
    N = len(rows); L = N - 1
    t = np.array(x[:L]); tof = np.array(x[L:2 * L]); pi = [int(v) for v in x[2 * L:]]
    arr = t + tof
    ready = np.r_[0.0, arr[:-1]]          # koha kur anija është gati te domatja e mëparshme

    K, R = [], []
    for k in range(L):
        Pmin = min(periudha(rows[pi[k]][0]), periudha(rows[pi[k + 1]][0]))
        h = Pmin / N_PER
        K.append((arr[k] - ready[k]) / h)  # rreshta të skanuar deri te përgjigjja
        R.append(tof[k] / Pmin)            # revolucione të harkut
    K = np.array(K); R = np.array(R)
    K_max = H * N_PER / min(periudha(r[0]) for r in rows)

    return {
        "N": N,
        "harku_mesatar_dite": np.mean(arr - ready),
        "K_mesatar": K.mean(),
        "K_mediana": np.median(K),
        "pika_mesatare": np.mean(K**2) / 2,   # E[K²]/2  -> rasti mesatar
        "pika_me_e_mira": 1,                  # K = 1    -> rasti më i mirë
        "pika_me_e_keqe": K_max**2 / 2,       # K_max²/2 -> rasti më i keq
        "R_mesatar": R.mean(),
    }


if __name__ == "__main__":
    print(f"{'Instanca':<9}{'N':>6}{'Harku mes.':>12}{'K mes.':>9}"
          f"{'Më i miri':>11}{'Mesatar':>10}{'Më i keqi':>14}{'Raporti':>10}{'R mes.':>8}")
    print(f"{'':<9}{'':>6}{'(ditë)':>12}{'':>9}{'(pika/EA)':>11}{'(pika/EA)':>10}{'(pika/EA)':>14}{'keq/mes':>10}")
    for inst in ["easy", "medium", "hard"]:
        s = analizo(inst)
        print(f"{inst:<9}{s['N']:>6}{s['harku_mesatar_dite']:>12.2f}{s['K_mesatar']:>9.0f}"
              f"{s['pika_me_e_mira']:>11}{s['pika_mesatare']:>10.0f}{s['pika_me_e_keqe']:>14.3g}"
              f"{s['pika_me_e_keqe'] / s['pika_mesatare']:>10.0f}{s['R_mesatar']:>8.2f}")
    print("\nPërfundim: rasti mesatar është 10^4–10^5 herë më i lirë se rasti më i keq, dhe kostoja")
    print("mesatare për hap NUK rritet me N (zvogëlohet), pra totali mesatar është Θ(N·B·w).")
