"""Kontroll i pavarur (Python/numpy) i fizikës: propagim Keplerian me variabla universale.
Përdoret nga verify.py për të vërtetuar që çdo hark Lambert i gjetur nga C++ e çon
anijen vërtet nga domatja i (në t) te domatja j (në t+tof)."""
import numpy as np

MU = 4.904869500000000e12
DAY = 86400.0


def stumpff(z):
    if z > 1e-8:
        s = np.sqrt(z); return (1 - np.cos(s)) / z, (s - np.sin(s)) / s**3
    if z < -1e-8:
        s = np.sqrt(-z); return (np.cosh(s) - 1) / (-z), (np.sinh(s) - s) / s**3
    return 0.5 - z / 24, 1 / 6 - z / 120


def propagate(r0, v0, dt, mu=MU):
    """Propagim me f,g dhe anomalinë universale chi (Newton). dt në sekonda."""
    r0 = np.asarray(r0, float); v0 = np.asarray(v0, float)
    R0 = np.linalg.norm(r0); vr0 = r0 @ v0 / R0
    alpha = 2 / R0 - v0 @ v0 / mu
    sm = np.sqrt(mu)
    if alpha > 0:  # orbitë eliptike: hiqen periudhat e plota (Newton konvergjon më mirë)
        dt = np.fmod(dt, 2 * np.pi * np.sqrt(1 / alpha**3 / mu))
    chi = sm * abs(alpha) * dt if alpha > 0 else sm * dt / R0
    for _ in range(200):
        z = alpha * chi * chi; C, S = stumpff(z)
        F = R0 * vr0 / sm * chi * chi * C + (1 - alpha * R0) * chi**3 * S + R0 * chi - sm * dt
        dF = R0 * vr0 / sm * chi * (1 - z * S) + (1 - alpha * R0) * chi * chi * C + R0
        d = F / dF; chi -= d
        if abs(d) < 1e-9: break
    z = alpha * chi * chi; C, S = stumpff(z)
    f = 1 - chi * chi / R0 * C
    g = dt - chi**3 / sm * S
    r = f * r0 + g * v0
    R = np.linalg.norm(r)
    fd = sm / (R * R0) * (alpha * chi**3 * S - chi)
    gd = 1 - chi * chi / R * C
    return r, fd * r0 + gd * v0


def eph(el, t_days, mu=MU):
    """Efemerida si pykep 2 planet.keplerian: el = (a,e,i,W,w,M0) me M0 anomali mesatare në t=0."""
    a, e, i, W, w, M0 = el
    n = np.sqrt(mu / a**3)
    M = M0 + n * t_days * DAY
    E = M
    for _ in range(50):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    b = np.sqrt(1 - e * e)
    rp = np.array([a * (np.cos(E) - e), a * b * np.sin(E), 0.0])
    k = np.sqrt(mu * a) / (a * (1 - e * np.cos(E)))
    vp = np.array([-k * np.sin(E), k * b * np.cos(E), 0.0])
    cO, sO, ci, si, cw, sw = np.cos(W), np.sin(W), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    Rm = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                   [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                   [sw * si, cw * si, ci]])
    return Rm @ rp, Rm @ vp
