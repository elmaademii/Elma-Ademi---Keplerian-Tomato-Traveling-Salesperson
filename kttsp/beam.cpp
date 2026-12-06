// beam.cpp — Beam search mbi tabelat EA (normale + exception).
// ./beam inst tabN.bin tabE.bin out.json B lam
#include "kttsp.hpp"
#include <algorithm>
#include <unordered_map>
#include <cstdint>
using namespace kttsp;

struct Tab {
    int n, np, NT; double g; std::vector<int> pidx; std::vector<float> arr, tof;
    void load(const char *fn) {
        FILE *f = fopen(fn, "rb"); fread(&n, 4, 1, f); fread(&np, 4, 1, f); fread(&NT, 4, 1, f); fread(&g, 8, 1, f);
        pidx.assign(n * n, -1);
        for (int p = 0; p < np; ++p) { int i, j; fread(&i, 4, 1, f); fread(&j, 4, 1, f); pidx[i * n + j] = p; }
        arr.resize((size_t)np * NT); tof.resize((size_t)np * NT);
        fread(arr.data(), 4, arr.size(), f); fread(tof.data(), 4, tof.size(), f); fclose(f);
    }
    // kthen mbërritjen (INF nëse s'ka), dhe tdep/tof
    double ea(int i, int j, double t, double *td = nullptr, double *tf = nullptr) const {
        int p = pidx[i * n + j]; if (p < 0) return INF;
        long k = (long)std::ceil(t / g - 1e-9); if (k >= NT) return INF; if (k < 0) k = 0;
        double a = arr[(size_t)p * NT + k]; if (!(a < 1e30)) return INF;
        if (td) { *tf = tof[(size_t)p * NT + k]; *td = a - *tf; }
        return a;
    }
};

struct S { int maxpos = -1; std::vector<uint64_t> vis; std::vector<short> route; std::vector<char> exc; int e = 0; double t = 0, score = 0; };

int main(int argc, char **argv) {
    Problem P; P.load(argv[1]); int n = P.n();
    Tab TN, TE; TN.load(argv[2]); TE.load(argv[3]);
    int B = atoi(argv[5]); double lam = atof(argv[6]);
    int W = (n + 63) / 64;
    std::vector<int> pos(n, 0);
    if (argc > 8) { std::ifstream rf(argv[8]); for (int k = 0; k < n; ++k) { int v; rf >> v; pos[v] = k; } }
    int slack = argc > 9 ? atoi(argv[9]) : 5; double lamP = argc > 10 ? atof(argv[10]) : 0;
    std::vector<std::vector<int>> adj(n); int lastD = 0; double lamD = argc > 7 ? atof(argv[7]) : 0;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) { auto ok = [&](int a, int b) { int p = TN.pidx[a * n + b]; return p >= 0 && TN.arr[(size_t)p * TN.NT] < 1e30; }; if (ok(i, j) || ok(j, i)) adj[i].push_back(j); }
    // kufiri i poshtëm i exceptions: komponentet e grafit normal mbi U ∪ {cur}, minus 1
    auto need = [&](const std::vector<uint64_t> &vis, int cur) {
        std::vector<char> seen(n, 0); int comps = 0; std::vector<int> st;
        auto isU = [&](int k) { return k == cur || !(vis[k / 64] >> (k % 64) & 1); };
        for (int r = -1; r < n; ++r) {
            int root = r < 0 ? cur : r;
            if (!isU(root) || seen[root]) continue;
            comps++; seen[root] = 1; st.push_back(root);
            while (!st.empty()) { int u = st.back(); st.pop_back(); for (int v : adj[u]) if (isU(v) && !seen[v]) { seen[v] = 1; st.push_back(v); } }
        }
        int D = 0;
        for (int u = 0; u < n; ++u) if (isU(u)) {
            int d = 0; for (int v : adj[u]) if (isU(v)) { if (++d >= 2) break; }
            int req = u == cur ? 1 : 2; if (d < req) D += req - d;
        }
        lastD = D; return std::max(comps - 1, (D - 1 + 1) / 2);
    };
    std::vector<S> beam;
    for (int s = 0; s < n; ++s) { S st; st.maxpos = pos[s]; st.vis.assign(W, 0); st.vis[s / 64] |= 1ULL << (s % 64); st.route = {(short)s}; st.t = 0; beam.push_back(st); }
    // inklinimi për "lënë pas" heuristikë: numri i nyjave të pavizituara në urë me |inc - inc_cur| > lam_thr nuk përdoret tani
    for (int step = 1; step < n; ++step) {
        std::unordered_map<uint64_t, S> best;
        best.reserve(beam.size() * 8);
        for (auto &s : beam) {
            int cur = s.route.back();
            for (int j = 0; j < n; ++j) {
                if (s.vis[j / 64] >> (j % 64) & 1) continue;
                double an = TN.ea(cur, j, s.t), ae = INF;
                if (s.e < P.n_exc) { ae = TE.ea(cur, j, s.t); if (ae >= an - 1e-3) ae = INF; }
                for (int m = 0; m < 2; ++m) {
                    double a = m ? ae : an; if (a == INF) continue;
                    int e2 = s.e + m;
                    uint64_t h = 1469598103934665603ULL;
                    for (int w = 0; w < W; ++w) { uint64_t v = s.vis[w] | (j / 64 == w ? 1ULL << (j % 64) : 0); h = (h ^ v) * 1099511628211ULL; h ^= h >> 29; }
                    h = (h ^ (uint64_t)(j * 8 + e2)) * 1099511628211ULL;
                    auto it = best.find(h);
                    double sc = a;
                    if (it != best.end() && it->second.score <= sc) continue;
                    S c; c.vis = s.vis; c.vis[j / 64] |= 1ULL << (j % 64); c.route = s.route; c.route.push_back(j); c.exc = s.exc; c.exc.push_back(m);
                    c.e = e2; c.t = a; c.score = sc; c.maxpos = std::max(s.maxpos, pos[j]);
                    best[h] = std::move(c);
                }
            }
        }
        // dominim i dobët: për të njëjtin (mask,cur) me më pak exceptions dhe kohë jo më të keqe — kapet pjesërisht nga çelësi
        std::vector<S> nb; nb.reserve(best.size());
        std::vector<S*> all; all.reserve(best.size());
        for (auto &kv : best) { kv.second.score = kv.second.t + lam * kv.second.e; all.push_back(&kv.second); }
        std::sort(all.begin(), all.end(), [](S *a, S *b) { return a->score < b->score; });
        // vlerëso me deficit: llogarit need për një grup më të madh, rendit sipas t + lamD*D
        std::vector<std::pair<double, S*>> sc;
        for (S *c : all) { if ((int)sc.size() >= 4 * B) break; int nd = need(c->vis, c->route.back()); if (c->e + nd <= P.n_exc) { int left = 0; for (int u = 0; u < n; ++u) if (!(c->vis[u / 64] >> (u % 64) & 1) && pos[u] < c->maxpos - slack) left++; sc.push_back({c->score + lamD * lastD + lamP * left, c}); } }
        std::sort(sc.begin(), sc.end(), [](auto &a, auto &b) { return a.first < b.first; });
        for (auto &q : sc) { if ((int)nb.size() >= B) break; nb.push_back(std::move(*q.second)); }
        if (nb.empty()) { fprintf(stderr, "dead at step %d\n", step);
            FILE *df = fopen("dead.txt", "w"); auto &s0 = beam[0]; fprintf(df, "%d %d %.3f\n", s0.route.back(), s0.e, s0.t);
            for (int u = 0; u < n; ++u) if (!(s0.vis[u / 64] >> (u % 64) & 1)) fprintf(df, "%d ", u); fprintf(df, "\n"); fclose(df); return 1; }
        beam.swap(nb);
        if (step % 8 == 0) { double bt = INF; for (auto &s : beam) bt = std::min(bt, s.t); fprintf(stderr, "step %d beam %zu tbest %.3f\n", step, beam.size(), bt); }
    }
    { std::sort(beam.begin(), beam.end(), [](const S &a, const S &b) { return a.t < b.t; });
      FILE *tf = fopen("topk.txt", "w"); for (size_t q = 0; q < beam.size() && q < 60; ++q) { fprintf(tf, "%.4f C", beam[q].t); for (auto v : beam[q].route) fprintf(tf, " %d", v); fprintf(tf, "\n"); } fclose(tf); }
    S *bs = &beam[0]; for (auto &s : beam) if (s.t < bs->t) bs = &s;
    printf("%.6f\n", bs->t);
    // shkruaj rrugën + flamujt exception (për rikohëzim të saktë më vonë)
    FILE *f = fopen(argv[4], "w");
    fprintf(f, "%.6f\n", bs->t);
    for (size_t k = 0; k < bs->route.size(); ++k) fprintf(f, "%d %d\n", bs->route[k], k ? (int)bs->exc[k - 1] : 0);
    fclose(f);
}
