// sdp.cpp — Programim dinamik i strukturuar (segmente) për KTTSP.
// Struktura: lista segmentesh; "F" = segment i lirë (DP mbi nënbashkësi, ekzakt për FIFO),
// "C" = zinxhir me rend fiks. Gjendja ndërmjet segmenteve: (nyja e fundit, nr. exceptions) -> koha më e hershme.
// Përdorimi: ./sdp inst.kttsp struct.txt out.json rev(0/1) nper lim_norm lim_exc
#include "kttsp.hpp"
#include <algorithm>
#include <map>
#include <thread>
#include <mutex>
#include <atomic>
using namespace kttsp;

struct Leg { double tdep = 0, tof = 0, arr = INF, dv = INF; bool ok = false; };
static int NPER = 120;
static double LIMN = 99.99, LIME = 599.9, HOR = 30.0;

Leg earliest(Problem &P, int i, int j, double t_ready, double lim, double t_cut, int nper) {
    Leg L;
    t_ready += 1e-7;
    double h = std::min(P.orb[i].period_days, P.orb[j].period_days) / nper;
    double tmin = P.min_tof + 1e-7;
    t_cut = std::min(t_cut, P.max_time);
    for (long k = 0;; ++k) {
        double T = t_ready + tmin + k * h;
        if (T > t_cut) return L;
        double best = INF, bt = 0, bf = 0;
        for (long m = 0; m <= k; ++m) {
            double tof = tmin + m * h, td = T - tof;
            double dv = P.transfer(i, j, td, tof);
            if (dv < best) { best = dv; bt = td; bf = tof; }
        }
        if (best <= lim) { L.ok = true; L.tdep = bt; L.tof = bf; L.dv = best; L.arr = bt + bf; break; }
    }
    for (double d = h / 2; d > 1e-8; d /= 2) {
        bool moved = true; int guard = 0;
        while (moved && guard++ < 60) {
            moved = false;
            const double mv[6][2] = {{-d, 0}, {0, -d}, {-d, -d}, {-d, d}, {d, -d}, {-2 * d, d}};
            for (auto &q : mv) {
                double td = L.tdep + q[0], tf = L.tof + q[1];
                if (td < t_ready || tf < tmin) continue;
                double arr = td + tf;
                if (arr > L.arr + 1e-12) continue;
                double dv = P.transfer(i, j, td, tf);
                if (dv <= lim && (arr < L.arr - 1e-12 || dv < L.dv - 1e-9)) { L.tdep = td; L.tof = tf; L.arr = arr; L.dv = dv; moved = true; break; }
            }
        }
    }
    return L;
}

double plane_angle(Problem &P, int a, int b) { double c = dot(P.orb[a].W, P.orb[b].W); return std::acos(std::max(-1.0, std::min(1.0, c))); }
double dv_lb(Problem &P, int a, int b) {
    double ra = P.orb[a].a, rb = P.orb[b].a;
    if (std::fabs(ra - rb) / std::max(ra, rb) > 0.3) return 400.0;
    double v = std::sqrt(MU / std::max(ra, rb));
    return 0.9 * 2 * v * std::sin(plane_angle(P, a, b) / 2);
}

