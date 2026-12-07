// tailbeam.cpp — rioptimizon pjesën e fundit të rrugës (pas pozicionit p0) me beam search dhe EA ekzakt.
// ./tailbeam inst in.json out.json p0 B w nper exc_first(0/1)
#include "ealib.hpp"
#include <algorithm>
#include <thread>
#include <mutex>
#include <atomic>

static Problem P;
double ang(int a, int b) { double c = dot(P.orb[a].W, P.orb[b].W); return std::acos(std::max(-1.0, std::min(1.0, c))); }
double ulat(int a, double t) { const Orbit &o = P.orb[a]; return o.argp + o.M0 + o.n * t * DAY2SEC; }

struct St { int e = 0; std::vector<int> r; std::vector<Leg> L; std::vector<char> vis; double t; };

int main(int argc, char **argv) {
    P.load(argv[1]);
    int p0 = atoi(argv[4]), B = atoi(argv[5]), W = atoi(argv[6]); NPER = atoi(argv[7]); int excFirst = atoi(argv[8]); int budget = argc > 9 ? atoi(argv[9]) : 0; double lamE = argc > 10 ? atof(argv[10]) : 2.0;
    LIMN = 99.99; LIME = 599.9;
    std::ifstream f(argv[2]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str();
    size_t a0 = s.find("\"x\""); a0 = s.find("[", a0); size_t b0 = s.find("]", a0);
    std::string body = s.substr(a0 + 1, b0 - a0 - 1); for (char &c : body) if (c == ',') c = ' ';
    std::istringstream is(body); std::vector<double> x; double v; while (is >> v) x.push_back(v);
    int n = P.n(), Ln = n - 1;
    std::vector<int> r(n); for (int k = 0; k < n; ++k) r[k] = llround(x[2 * Ln + k]);
    St s0; s0.vis.assign(n, 0);
    for (int k = 0; k <= p0; ++k) { s0.r.push_back(r[k]); s0.vis[r[k]] = 1; }
    for (int k = 0; k < p0; ++k) { Leg l; l.ok = true; l.tdep = x[k]; l.tof = x[Ln + k]; l.arr = x[k] + x[Ln + k]; s0.L.push_back(l); }
    s0.t = p0 ? s0.L.back().arr : 0;
    int rem = n - 1 - p0;
    fprintf(stderr, "prefiks deri %d (t=%.4f), mbeten %d, origjinali %.4f\n", p0, s0.t, rem, x[Ln - 1] + x[2 * Ln - 1]);
    std::vector<St> beam = {s0};
    std::vector<std::vector<int>> adj(n);
    for (int i = 0; i < n; ++i) if (!s0.vis[i] || i == s0.r.back()) for (int j = 0; j < n; ++j) if (j != i && !s0.vis[j])
        if (std::fabs(P.orb[j].a - P.orb[i].a) < 0.2 * P.orb[j].a && 2 * std::sqrt(MU / P.orb[j].a) * std::sin(ang(i, j) / 2) <= 99) adj[i].push_back(j);
    auto okState = [&](const St &st, int j) {  // asnjë nyje e pavizituar pa fqinj normal (nëse s'ka exceptions)
        if (st.e < budget) return true;
        bool L = P.orb[j].a < 1e7;
        for (int u = 0; u < n; ++u) if (!st.vis[u] && u != j && (P.orb[u].a < 1e7) != L) return false;
        return true;
    };
    for (int step = 0, att = 0; step < rem; ++step) {
        bool exc = step == 0 && excFirst; double CUT = att ? 25.0 : 3.5; int WW = att ? 1000 : W;
        std::vector<std::tuple<int, int>> tasks; std::vector<char> tex;
        for (int b = 0; b < (int)beam.size(); ++b) {
            const St &st = beam[b]; int cur = st.r.back();
            std::vector<std::pair<double, int>> c;
            for (int j = 0; j < n; ++j) if (!st.vis[j]) {
                bool nrm = std::fabs(P.orb[j].a - P.orb[cur].a) < 0.2 * P.orb[j].a && 2 * std::sqrt(MU / P.orb[j].a) * std::sin(ang(cur, j) / 2) <= 99;
                bool canE = exc || (st.e < budget && ang(cur, j) < 0.5);
                if (!nrm && !canE) continue;
                double d = std::remainder(ulat(j, st.t) - ulat(cur, st.t), 2 * PI); if (d < 0) d += 2 * PI;  // përpara
                c.push_back({std::min(d, 2 * PI - d + 0.5) + 3 * ang(cur, j), j});
            }
            std::sort(c.begin(), c.end());
            int lim = exc ? 3 * WW : WW;
            for (int q = 0; q < (int)c.size() && q < lim; ++q) { tasks.push_back({b, c[q].second}); tex.push_back(0); }
            bool curL = P.orb[cur].a < 1e7; bool Lleft = false; if (curL) for (int u = 0; u < n; ++u) if (!st.vis[u] && P.orb[u].a < 1e7) { Lleft = true; break; }
            if (!exc && st.e < budget && !(curL && Lleft)) { int cnt = 0; for (auto &cc : c) { int j = cc.second; if (std::fabs(P.orb[j].a - P.orb[cur].a) > 0.2 * P.orb[j].a && cnt < 3) { tasks.push_back({b, j}); tex.push_back(1); cnt++; } } }
        }
        std::vector<std::tuple<double, int, int, Leg>> res(tasks.size());
        std::atomic<size_t> nx{0};
        auto work = [&]() { Problem Pl = P; while (true) { size_t id = nx++; if (id >= tasks.size()) break; auto [b, j] = tasks[id];
            bool E = exc || tex[id]; Leg l = earliest(Pl, beam[b].r.back(), j, beam[b].t, E ? LIME : LIMN, beam[b].t + (E ? 1.0 : (Pl.orb[j].a < 1e7 ? std::min(CUT, 1.5) : CUT)), NPER); l.ok = l.ok; res[id] = {l.ok ? l.arr + (tex[id] ? lamE : 0) : INF, b, j, l}; if (tex[id]) std::get<3>(res[id]).dv = -1; } };
        std::vector<std::thread> th; for (int k = 0; k < 2; ++k) th.emplace_back(work); for (auto &t : th) t.join();
        std::sort(res.begin(), res.end(), [](auto &a, auto &b) { return std::get<0>(a) < std::get<0>(b); });
        std::vector<St> nb; std::vector<std::pair<int, int>> seen;
        for (auto &q : res) {
            if ((int)nb.size() >= B) break;
            double t = std::get<0>(q); if (t == INF) break;
            int b = std::get<1>(q), j = std::get<2>(q);
            { St tmp = beam[b]; if (std::get<3>(q).dv < 0) tmp.e++; if (!okState(tmp, j)) continue; }
            St ns = beam[b]; Leg lg = std::get<3>(q); if (lg.dv < 0) ns.e++; ns.r.push_back(j); ns.vis[j] = 1; ns.L.push_back(lg); ns.t = lg.arr; nb.push_back(std::move(ns));
        }
        if (nb.empty()) { if (att) { fprintf(stderr, "dead %d\n", step); return 1; } fprintf(stderr, "  [hapi %d: provë e zgjeruar]\n", step); att = 1; --step; continue; }
        att = 0;
        beam.swap(nb);
        if (step % 25 == 0) fprintf(stderr, " hapi %d t=%.4f\n", step, beam[0].t);
    }
    St *bp = &beam[0]; for (auto &b : beam) if (b.t < bp->t) bp = &b; St &bs = *bp;
    printf("%.6f\n", bs.t);
    FILE *o = fopen(argv[3], "w");
    fprintf(o, "{\"objective_days\":%.10f,\"x\":[", bs.t);
    for (int k = 0; k < Ln; ++k) fprintf(o, "%.17g,", bs.L[k].tdep);
    for (int k = 0; k < Ln; ++k) fprintf(o, "%.17g,", bs.L[k].tof);
    for (int k = 0; k < n; ++k) fprintf(o, "%d%s", bs.r[k], k < Ln ? "," : "");
    fprintf(o, "]}\n"); fclose(o);
}
