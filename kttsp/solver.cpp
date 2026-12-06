// solver.cpp — Zgjidhës për SpOC-4 Keplerian Tomato TSP
//
// Ideja kryesore (shih RAPORTI):
//  1. Struktura e instancës: dy "guaska" orbitale (a≈3 750 km dhe a≈15 000 km), të gjitha me RAAN≈0,
//     pra planet ndryshojnë vetëm nga inklinimi. Ndryshimi i planit kushton ≈ 2·v·sin(Δi/2), prandaj
//     renditja e natyrshme është sipas inklinimit; kalimet ndërmjet guaskave (≈514 m/s Hohmann) kërkojnë
//     manovrat "exception" (≤600 m/s, maks. E=5).
//  2. Për një renditje fikse, problemi i kohës është FIFO (lejohet pritja): mbërritja më e hershme te
//     domatja k+1 varet në mënyrë jo-zbritëse nga koha e gatishmërisë te k ⇒ kalimi greedy përpara
//     (earliest-arrival për çdo hap) është OPTIMAL për atë renditje. Kështu kërkimi bëhet vetëm mbi renditjet.
//  3. Kërkimi mbi renditjet: Beam Search me dritare (B gjendje, w kandidatë) mbi një renditje-makro.
//  4. Primitivi EA(i,j,t): skanim i rrjetës (t_dep, tof) sipas kohës së mbërritjes në rritje (diagonale),
//     ndalim te pika e parë e vlefshme, pastaj rafinim lokal (pattern search) për ta afruar mbërritjen.
//
// Përdorimi: ./solver instance.kttsp out.json [B=8] [w=4] [nper=100] [plan=0|1] [threads=2]
#include "kttsp.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <queue>
#include <thread>
#include <unordered_map>
using namespace kttsp;

static double DV_MARGIN = 0.5;  // m/s rezervë sigurie ndaj evaluatorit zyrtar

struct Leg { double tdep = 0, tof = 0, arr = INF, dv = INF; bool ok = false, exc = false; };

// ------------------------------------------------------------------ primitivi Earliest-Arrival
// Kthen transferimin i->j me mbërritjen më të hershme (në rrjetë + rafinim) me ΔV ≤ lim,
// duke u nisur jo më herët se t_ready dhe duke mbërritur jo më vonë se t_cut.
// Kompleksiteti: O(K^2 · R) ku K = (t_arr - t_ready)/h rreshtat e skanuar, R ≤ 20 revolucione.
Leg earliest(Problem &P, int i, int j, double t_ready, double lim, double t_cut, int nper) {
    Leg L;
    t_ready += 1e-9;  // rezervë numerike: t_i + tof_i < t_{i+1} edhe pas rrumbullakimit
    double h = std::min(P.orb[i].period_days, P.orb[j].period_days) / nper;
    double tmin = P.min_tof;
    t_cut = std::min(t_cut, P.max_time);
    for (long k = 0;; ++k) {
        double T = t_ready + tmin + k * h;  // koha e mbërritjes e këtij rreshti diagonal
        if (T > t_cut) return L;
        double best = INF; double bt = 0, bf = 0;
        for (long m = 0; m <= k; ++m) {  // tof = tmin + m h, t_dep = t_ready + (k-m) h
            double tof = tmin + m * h, td = T - tof;
            double dv = P.transfer(i, j, td, tof);
            if (dv < best) { best = dv; bt = td; bf = tof; }
        }
        if (best <= lim) { L.ok = true; L.tdep = bt; L.tof = bf; L.dv = best; L.arr = bt + bf; break; }
    }
    // Rafinim lokal (pattern search): ul mbërritjen duke ruajtur ΔV ≤ lim, t_dep ≥ t_ready, tof ≥ tmin
    for (double d = h / 2; d > 1e-7; d /= 2) {
        bool moved = true; int guard = 0;
        while (moved && guard++ < 50) {
            moved = false;
            const double mv[5][2] = {{-d, 0}, {0, -d}, {-d, -d}, {-d, d}, {d, -d}};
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

// ------------------------------------------------------------------ renditja makro
// Guaska e brendshme ndahet në grupe sipas inklinimit; grupet skajore vendosen në skaje,
// grupet e mesme futen në zinxhirin e jashtëm aty ku u përket inklinimi.
std::vector<int> macro_order(const Problem &P, bool reverse) {
    int n = P.n();
    std::vector<int> outer, inner;
    for (int k = 0; k < n; ++k) (P.orb[k].a < 1e7 ? inner : outer).push_back(k);
    auto byinc = [&](int a, int b) { return P.orb[a].inc < P.orb[b].inc; };
    std::sort(outer.begin(), outer.end(), byinc);
    std::sort(inner.begin(), inner.end(), byinc);
    std::vector<std::vector<int>> cl;
    for (int k : inner) {
        if (cl.empty() || P.orb[k].inc - P.orb[cl.back().back()].inc > 0.35) cl.push_back({});
        cl.back().push_back(k);
    }
    std::vector<int> seq;
    if (cl.empty()) seq = outer;
    else {
        size_t pos = 0;
        for (size_t c = 0; c < cl.size(); ++c) {
            double ctr = 0; for (int k : cl[c]) ctr += P.orb[k].inc; ctr /= cl[c].size();
            if (c == cl.size() - 1) while (pos < outer.size()) seq.push_back(outer[pos++]);
            else if (c > 0) while (pos < outer.size() && P.orb[outer[pos]].inc < ctr) seq.push_back(outer[pos++]);
            for (int k : cl[c]) seq.push_back(k);
        }
    }
    if (reverse) std::reverse(seq.begin(), seq.end());
    return seq;
}

// ------------------------------------------------------------------ Beam Search
struct State {
    std::vector<int> route; std::vector<Leg> legs; std::vector<char> vis;
    double t = 0, score = 0; int exc = 0, maxpos = -1;
};

struct Ctx {
    Problem *P; std::vector<int> seq, grp; double lam; int B, w, nper, G = 2;
    bool inner(int k) const { return P->orb[k].a < 1e7; }
    double plane_angle(int a, int b) const { double c = dot(P->orb[a].W, P->orb[b].W); return std::acos(std::max(-1.0, std::min(1.0, c))); }
    // Kufi i poshtëm gjeometrik i ΔV (ndryshim plani) për të shmangur llogaritjet e kota — O(1)
    double dv_lb(int a, int b) const {
        if (inner(a) != inner(b)) return 400.0;
        double v = std::sqrt(MU / std::max(P->orb[a].a, P->orb[b].a));
        return 0.9 * 2 * v * std::sin(plane_angle(a, b) / 2);
    }
    // grupet: elemente të njëpasnjëshme të rendit makro me të njëjtën guaskë dhe inklinim brenda gthr
    void build_groups(double gthr) {
        grp.assign(P->n(), 0); int g = 0; int start = seq[0];
        for (size_t q = 0; q < seq.size(); ++q) {
            int k = seq[q];
            if (q > 0 && (inner(k) != inner(start) || std::fabs(P->orb[k].inc - P->orb[start].inc) > gthr)) { g++; start = k; }
            grp[k] = g;
        }
    }
    // sa kalime guaske nevojiten ende nëse vizitojmë c dhe pastaj të pavizituarat në rendin makro — O(N)
    int switches_needed(const State &s, int c) const {
        int cnt = 0; bool cur = inner(c);
        for (int k : seq) if (!s.vis[k] && k != c) { if (inner(k) != cur) { cnt++; cur = inner(k); } }
        return cnt;
    }
    // elementë të "lënë pas" (në grupe para grupit maksimal të vizituar) — penalizohen me lam ditë secili
    int skipped(const State &s, int c) const {
        int mg = std::max(s.maxpos, grp[c]), cnt = 0;
        for (int k : seq) { if (grp[k] >= mg) break; if (!s.vis[k] && k != c) cnt++; }
        return cnt;
    }
    // heuristikë e lirë O(1): distanca fazore (argumenti i gjerësisë) + këndi i planit
    double phase_h(int a, int b, double t) const {
        const Orbit &A = P->orb[a], &Bo = P->orb[b];
        double ua = A.argp + A.M0 + A.n * t * DAY2SEC, ub = Bo.argp + Bo.M0 + Bo.n * t * DAY2SEC;
        double d = std::remainder(ub - ua, 2 * PI);
        static const double SG = getenv("PH_SIGN") ? atof(getenv("PH_SIGN")) : 0.0;   // +1: preferon përpara, -1: prapa
        static const double AL = getenv("PH_ALPHA") ? atof(getenv("PH_ALPHA")) : 1.0; // penalizim për drejtimin tjetër
        static const double PW = getenv("PH_W") ? atof(getenv("PH_W")) : 5.0;         // pesha e këndit të planit
        double ph = std::fabs(d);
        if (SG != 0.0 && d * SG < 0) ph *= AL;
        return ph + PW * plane_angle(a, b);
    }
    // kandidatët: të pavizituarit në G grupet e para të papërfunduara, renditur sipas heuristikës, top-w
    std::vector<int> candidates(const State &s) const {
        std::vector<std::pair<double, int>> pool; int g0 = -1;
        int cur = s.route.back();
        for (int k : seq) {
            if (s.vis[k]) continue;
            if (g0 < 0) g0 = grp[k];
            if (grp[k] >= g0 + G) break;
            pool.push_back({phase_h(cur, k, s.t) + 0.5 * (grp[k] - g0), k});
        }
        std::sort(pool.begin(), pool.end());
        std::vector<int> c;
        for (int q = 0; q < (int)pool.size() && q < w; ++q) c.push_back(pool[q].second);
        return c;
    }
};

struct Child { int parent, cand; Leg leg; double score; };

State beam_search(Ctx &C, int threads) {
    Problem &P = *C.P; int n = P.n();
    std::vector<State> beam;
    for (int q = 0; q < n && C.grp[C.seq[q]] < C.G; ++q) {  // fillimi: çdo element i G grupeve të para
        State s; s.vis.assign(n, 0); int c = C.seq[q];
        s.route = {c}; s.vis[c] = 1; s.t = P.t0; s.maxpos = C.grp[c]; s.score = 0; beam.push_back(s);
    }
    for (int step = 1; step < n; ++step) {
        // detyrat (gjendje, kandidat)
      for (int attempt = 0;; ++attempt) {
        std::vector<std::pair<int, int>> tasks;
        int saveW = C.w, saveG = C.G;
        if (attempt > 0) { C.w = 1000; C.G = saveG + 2 * attempt; }  // rrugëdalje: zgjero kandidatët
        for (int b = 0; b < (int)beam.size(); ++b) {
            for (int k : C.candidates(beam[b])) tasks.push_back({b, k});
        }
        C.w = saveW; C.G = saveG;
        double horizon = 40.0 * (1 + attempt);
        // sort: kandidatët që ndjekin rendin makro së pari (gjejnë shpejt një kufi të mirë)
        std::stable_sort(tasks.begin(), tasks.end(), [&](auto &x, auto &y) { return C.grp[x.second] < C.grp[y.second]; });
        std::mutex mx; std::atomic<size_t> next{0};
        auto cmp = [](const Child &a, const Child &b) { return a.score < b.score; };
        std::priority_queue<Child, std::vector<Child>, decltype(cmp)> heap(cmp);  // max-heap me B më të mirët
        std::unordered_map<long long, double> seen;
        auto bound = [&]() { std::lock_guard<std::mutex> g(mx); return (int)heap.size() >= C.B ? heap.top().score : INF; };
        auto push = [&](Child ch) {
            std::lock_guard<std::mutex> g(mx);
            if ((int)heap.size() < C.B) heap.push(ch);
            else if (ch.score < heap.top().score) { heap.pop(); heap.push(ch); }
        };
        auto worker = [&]() {
            Problem Pl = P; Pl.n_lambert = 0;  // kopje lokale (numëruesi pa garë)
            while (true) {
                size_t id = next++; if (id >= tasks.size()) break;
                auto [b, c] = tasks[id]; const State &s = beam[b]; int cur = s.route.back();
                double pen = C.lam * C.skipped(s, c);
                int need = C.switches_needed(s, c);
                bool sw = C.inner(cur) != C.inner(c);
                int exc_after_normal = s.exc;
                double lb = C.dv_lb(cur, c);
                Leg best;
                if (!sw && lb <= P.dv_max - DV_MARGIN && exc_after_normal + need <= P.n_exc) {
                    double cut = std::min(s.t + horizon, bound() - pen);
                    best = earliest(Pl, cur, c, s.t, P.dv_max - DV_MARGIN, cut, C.nper);
                }
                if (s.exc + 1 + need <= P.n_exc && lb <= P.dv_exc - 1.0) {
                    double cut = std::min(best.ok ? best.arr - 0.05 : s.t + horizon, bound() - pen);
                    Leg le = earliest(Pl, cur, c, s.t, P.dv_exc - 1.0, cut, C.nper);
                    if (le.ok && (!best.ok || le.arr < best.arr - 0.05)) { best = le; best.exc = true; }
                }
                if (best.ok) push({b, c, best, best.arr + pen});
            }
            std::lock_guard<std::mutex> g(mx); P.n_lambert += Pl.n_lambert;
        };
        std::vector<std::thread> th; for (int t = 0; t < threads; ++t) th.emplace_back(worker);
        for (auto &t : th) t.join();
        if (heap.empty()) {
            fprintf(stderr, "  [hapi %d: asnjë fëmijë, provë %d me kandidatë të zgjeruar]\n", step, attempt + 1);
            if (attempt >= 3) { fprintf(stderr, "Beam bosh në hapin %d!\n", step); exit(2); }
            continue;
        }
        std::vector<State> nb;
        std::vector<Child> ch; while (!heap.empty()) { ch.push_back(heap.top()); heap.pop(); }
        std::sort(ch.begin(), ch.end(), [](auto &a, auto &b) { return a.score < b.score; });
        for (auto &c : ch) {
            State s = beam[c.parent];
            s.route.push_back(c.cand); s.vis[c.cand] = 1; s.legs.push_back(c.leg);
            s.t = c.leg.arr; s.exc += c.leg.exc; s.maxpos = std::max(s.maxpos, C.grp[c.cand]); s.score = c.score;
            // eliminim i dublikatave (e njëjta bashkësi + pozicion): mbajmë më të mirën
            long long key = c.cand * 31LL + s.exc; for (int k = 0; k < n; ++k) if (s.vis[k]) key = key * 1000003LL + k;
            if (seen.count(key)) continue;
            seen[key] = s.score;
            nb.push_back(std::move(s));
        }
        beam.swap(nb);
        break;
      }
        if (step % 10 == 0 || step == n - 1)
            fprintf(stderr, "  hapi %4d/%d  t_best=%.4f d  exc=%d  beam=%zu  lambert=%lld\n", step, n - 1, beam[0].t, beam[0].exc, beam.size(), P.n_lambert);
    }
    State best = beam[0];
    for (auto &s : beam) if (s.t < best.t) best = s;
    return best;
}

// Programim Dinamik i kohëve për renditje FIFO fikse:  A[k][e] = mbërritja më e hershme te route[k]
// duke përdorur e manovra exception. Meqë problemi është FIFO, vlera minimale për (k,e) dominon
// çdo histori tjetër ⇒ DP është optimal (në rrjetën e EA) për renditjen e dhënë dhe vendos vetë se
// KU t'i përdorë exceptions. Kompleksiteti: O(N · (E+1) · C_EA).
bool dp_retime(Problem &P, Ctx &C, State &s, int nper) {
    int n = (int)s.route.size(), E = P.n_exc;
    std::vector<std::vector<double>> A(n, std::vector<double>(E + 1, INF));
    std::vector<std::vector<Leg>> par(n, std::vector<Leg>(E + 1));
    std::vector<std::vector<int>> pe(n, std::vector<int>(E + 1, -1));
    A[0][0] = P.t0;
    for (int k = 0; k + 1 < n; ++k) {
        int a = s.route[k], b = s.route[k + 1];
        double lb = C.dv_lb(a, b);
        double bestprev = INF;
        for (int e = 0; e <= E; ++e) {
            double t = A[k][e];
            if (!(t < bestprev - 1e-9)) continue;  // e dominuar nga një gjendje me më pak exceptions
            bestprev = t;
            Leg Ln;
            if (lb <= P.dv_max - DV_MARGIN) {
                Ln = earliest(P, a, b, t, P.dv_max - DV_MARGIN, std::min(t + 40.0, A[k + 1][e] - 1e-9), nper);
                if (Ln.ok && Ln.arr < A[k + 1][e]) { A[k + 1][e] = Ln.arr; par[k + 1][e] = Ln; pe[k + 1][e] = e; }
            }
            if (e < E && lb <= P.dv_exc - 1.0) {
                double cut = std::min(Ln.ok ? Ln.arr - 0.01 : t + 40.0, A[k + 1][e + 1] - 1e-9);
                Leg Lx = earliest(P, a, b, t, P.dv_exc - 1.0, cut, nper);
                if (Lx.ok && Lx.arr < A[k + 1][e + 1]) { Lx.exc = true; A[k + 1][e + 1] = Lx.arr; par[k + 1][e + 1] = Lx; pe[k + 1][e + 1] = e; }
            }
        }
    }
    int be = -1; double bt = INF;
    for (int e = 0; e <= E; ++e) if (A[n - 1][e] < bt) { bt = A[n - 1][e]; be = e; }
    if (be < 0) return false;
    std::vector<Leg> legs(n - 1);
    for (int k = n - 1, e = be; k > 0; --k) { legs[k - 1] = par[k][e]; e = pe[k][e]; }
    s.legs = legs; s.t = bt; s.exc = 0; for (auto &l : legs) s.exc += l.exc;
    return true;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: solver inst.kttsp out.json [B] [w] [nper] [plan] [threads] [lambda]\n"); return 1; }
    Problem P; if (!P.load(argv[1])) { fprintf(stderr, "s'lexohet %s\n", argv[1]); return 1; }
    Ctx C; C.P = &P;
    C.B = argc > 3 ? atoi(argv[3]) : 8;
    C.w = argc > 4 ? atoi(argv[4]) : 4;
    C.nper = argc > 5 ? atoi(argv[5]) : 100;
    int plan = argc > 6 ? atoi(argv[6]) : 0;
    int threads = argc > 7 ? atoi(argv[7]) : 2;
    C.lam = argc > 8 ? atof(argv[8]) : 3.0;
    C.seq = macro_order(P, plan == 1);
    C.G = argc > 9 ? atoi(argv[9]) : 2;
    C.build_groups((argc > 10 ? atof(argv[10]) : 0.5) * PI / 180);
    fprintf(stderr, "N=%d tmax=%.1f dvmax=%.0f exc=%d  B=%d w=%d nper=%d plan=%d\n", P.n(), P.max_time, P.dv_max, P.n_exc, C.B, C.w, C.nper, plan);
    auto t0 = std::chrono::steady_clock::now();
    State s = beam_search(C, threads);
    double f1 = s.t;
    { State r = s; if (dp_retime(P, C, r, C.nper * 2) && r.t < s.t) s = r; }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    fprintf(stderr, "Objektivi: beam=%.6f  pas retime=%.6f ditë   (%.1f s, %lld zgjidhje Lambert)\n", f1, s.t, secs, P.n_lambert);
    FILE *f = fopen(argv[2], "w");
    int L = (int)s.legs.size();
    fprintf(f, "{\"instance\":\"%s\",\"objective_days\":%.10f,\"seconds\":%.1f,\"lambert_calls\":%lld,\"B\":%d,\"w\":%d,\"nper\":%d,\"plan\":%d,\n\"x\":[", argv[1], s.t, secs, P.n_lambert, C.B, C.w, C.nper, plan);
    for (int k = 0; k < L; ++k) fprintf(f, "%.17g,", s.legs[k].tdep);
    for (int k = 0; k < L; ++k) fprintf(f, "%.17g,", s.legs[k].tof);
    for (int k = 0; k <= L; ++k) fprintf(f, "%d%s", s.route[k], k < L ? "," : "");
    fprintf(f, "]}\n"); fclose(f);
    return 0;
}
