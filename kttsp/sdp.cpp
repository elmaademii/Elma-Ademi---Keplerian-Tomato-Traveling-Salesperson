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

struct St { double t = INF; std::vector<int> route; std::vector<Leg> legs; };
// gjendjet: key = node*16 + e
using States = std::map<int, St>;
static int E;

// zgjat gjendjen s me harkun cur->nxt; kthen deri në 2 gjendje të reja (normal, exception)
void extend(Problem &P, const St &s, int e, int nxt, double cutN, double cutE, std::vector<std::pair<int, St>> &out) {
    int cur = s.route.back();
    double lb = dv_lb(P, cur, nxt);
    Leg Ln;
    if (lb <= LIMN) {
        Ln = earliest(P, cur, nxt, s.t, LIMN, std::min(s.t + HOR, cutN), NPER);
        if (Ln.ok) { St ns = s; ns.route.push_back(nxt); ns.legs.push_back(Ln); ns.t = Ln.arr; out.push_back({e, ns}); }
    }
    if (e < E && lb <= LIME) {
        double c = std::min(Ln.ok ? Ln.arr - 1e-3 : s.t + HOR, cutE);
        Leg Lx = earliest(P, cur, nxt, s.t, LIME, c, NPER);
        if (Lx.ok) { St ns = s; ns.route.push_back(nxt); ns.legs.push_back(Lx); ns.t = Lx.arr; out.push_back({e + 1, ns}); }
    }
}

int main(int argc, char **argv) {
    Problem P; P.load(argv[1]);
    std::ifstream sf(argv[2]);
    std::vector<std::pair<char, std::vector<int>>> segs; std::string line;
    while (std::getline(sf, line)) {
        if (line.empty()) continue; std::istringstream is(line); char c; is >> c; std::vector<int> v; int x; while (is >> x) v.push_back(x);
        segs.push_back({c, v});
    }
    int rev = atoi(argv[4]); NPER = atoi(argv[5]); LIMN = atof(argv[6]); LIME = atof(argv[7]);
    if (argc > 8) HOR = atof(argv[8]);
    if (rev) { std::reverse(segs.begin(), segs.end()); for (auto &s : segs) if (s.first == 'C') std::reverse(s.second.begin(), s.second.end()); }
    E = P.n_exc;
    States cur;  // bosh = fillimi
    bool first = true;
    for (auto &sg : segs) {
        std::vector<int> &V = sg.second; int m = V.size();
        States nxt;
        auto better = [&](States &S, int key, St &&s) { auto it = S.find(key); if (it == S.end() || s.t < it->second.t) S[key] = std::move(s); };
        if (sg.first == 'C') {
            States S;
            if (first) { St s; s.t = P.t0; s.route = {V[0]}; S[V[0] * 16] = s; }
            else for (auto &kv : cur) {
                std::vector<std::pair<int, St>> o; extend(P, kv.second, kv.first % 16, V[0], INF, INF, o);
                for (auto &p : o) better(S, V[0] * 16 + p.first, std::move(p.second));
            }
            for (int q = 1; q < m; ++q) {
                States S2;
                for (auto &kv : S) {
                    std::vector<std::pair<int, St>> o;
                    auto it = S2.find(V[q] * 16 + kv.first % 16);
                    extend(P, kv.second, kv.first % 16, V[q], it == S2.end() ? INF : it->second.t, INF, o);
                    for (auto &p : o) better(S2, V[q] * 16 + p.first, std::move(p.second));
                }
                // dominim: gjendje me më shumë exceptions dhe kohë jo më të mirë hidhet
                States S3; double bestt = INF;
                for (auto &kv : S2) if (kv.second.t < bestt - 1e-9) { bestt = kv.second.t; S3.insert(kv); }
                S.swap(S3);
            }
            nxt = S;
        } else {
            // DP mbi nënbashkësi: dp[mask][last][e]
            int NS = 1 << m;
            std::vector<St> dp((size_t)NS * m * (E + 1));
            auto idx = [&](int mask, int l, int e) { return ((size_t)mask * m + l) * (E + 1) + e; };
            for (int l = 0; l < m; ++l) {
                if (first) { St s; s.t = P.t0; s.route = {V[l]}; dp[idx(1 << l, l, 0)] = s; continue; }
                for (auto &kv : cur) {
                    std::vector<std::pair<int, St>> o; extend(P, kv.second, kv.first % 16, V[l], dp[idx(1 << l, l, kv.first % 16)].t, INF, o);
                    for (auto &p : o) { auto &d = dp[idx(1 << l, l, p.first)]; if (p.second.t < d.t) d = std::move(p.second); }
                }
            }
            std::vector<int> masks(NS); for (int i = 0; i < NS; ++i) masks[i] = i;
            std::sort(masks.begin(), masks.end(), [](int a, int b) { return __builtin_popcount(a) < __builtin_popcount(b); });
            for (int mask : masks) {
                if (!mask) continue;
                // detyrat paralele
                std::vector<std::tuple<int, int, int>> tasks;
                for (int l = 0; l < m; ++l) if (mask >> l & 1) {
                    double bestt = INF;
                    for (int e = 0; e <= E; ++e) {
                        St &s = dp[idx(mask, l, e)]; if (s.t == INF) continue;
                        if (!(s.t < bestt - 1e-9)) continue; bestt = s.t;  // dominim
                        for (int nx = 0; nx < m; ++nx) if (!(mask >> nx & 1)) tasks.push_back({l, e, nx});
                    }
                }
                std::mutex mx; std::atomic<size_t> nt{0};
                auto work = [&]() {
                    Problem Pl = P;
                    while (true) {
                        size_t id = nt++; if (id >= tasks.size()) break;
                        auto [l, e, nx] = tasks[id];
                        St &s = dp[idx(mask, l, e)];
                        std::vector<std::pair<int, St>> o; extend(Pl, s, e, V[nx], INF, INF, o);
                        std::lock_guard<std::mutex> g(mx);
                        for (auto &p : o) { auto &d = dp[idx(mask | 1 << nx, nx, p.first)]; if (p.second.t < d.t) d = std::move(p.second); }
                    }
                };
                std::vector<std::thread> th; for (int k = 0; k < 2; ++k) th.emplace_back(work); for (auto &t : th) t.join();
            }
            for (int l = 0; l < m; ++l) for (int e = 0; e <= E; ++e) { St &s = dp[idx(NS - 1, l, e)]; if (s.t < INF) better(nxt, V[l] * 16 + e, std::move(s)); }
        }
        cur.swap(nxt); first = false;
        fprintf(stderr, "segment %c(%d): ", sg.first, m);
        for (auto &kv : cur) fprintf(stderr, "[n%d e%d %.3f] ", kv.first / 16, kv.first % 16, kv.second.t);
        fprintf(stderr, "\n");
        if (cur.empty()) { fprintf(stderr, "INFEASIBLE\n"); return 1; }
    }
    St best; for (auto &kv : cur) if (kv.second.t < best.t) best = kv.second;
    printf("%.6f\n", best.t);
    FILE *f = fopen(argv[3], "w"); int L = best.legs.size();
    fprintf(f, "{\"objective_days\":%.10f,\"x\":[", best.t);
    for (int k = 0; k < L; ++k) fprintf(f, "%.17g,", best.legs[k].tdep);
    for (int k = 0; k < L; ++k) fprintf(f, "%.17g,", best.legs[k].tof);
    for (int k = 0; k <= L; ++k) fprintf(f, "%d%s", best.route[k], k < L ? "," : "");
    fprintf(f, "]}\n"); fclose(f);
}
