// improve.cpp — Kërkim lokal me dritare (Windowed Branch & Bound) mbi një zgjidhje KTTSP.
//
// Ideja: për një dritare pozicionesh p..p+k, mbajmë fikse domaten e fillimit route[p] dhe të fundit route[p+k],
// dhe provojmë TË GJITHA renditjet e k-1 domateve të brendshme (Branch & Bound, prerje me mbërritjen më të mirë).
// Sipas lemës FIFO: nëse mbërrijmë më herët te route[p+k], pjesa tjetër e rrugës mbetet e vlefshme
// (mund të presim) dhe vetëm përmirësohet pas rikohëzimit (EA hap pas hapi). Pra çdo lëvizje e pranuar
// NUK e përkeqëson kurrë objektivin.
// Kompleksiteti i një dritareje: O((k-1)! · k · C_EA) në rastin më të keq; B&B pret shumicën e degëve.
// Përdorimi: ./improve instanca.kttsp hyrja.json dalja.json [k=5] [kalime=3] [nper=60]
#include "solver_lib.cpp"  // krijohet automatikisht: solver.cpp me main() të riemërtuar
#include <regex>

struct Sol { std::vector<int> route; std::vector<Leg> legs; std::vector<double> ready; };

static Problem P; static int NPER = 60; static Ctx *CX;

double limFor(const Leg &L) { return L.exc ? P.dv_exc - 1.0 : P.dv_max - DV_MARGIN; }

// rikohëzim FIFO nga pozicioni p: ready[q+1] = min(EA i ri, harku i vjetër nëse ende i vlefshëm)
void retime_from(Sol &S, int p) {
    int n = S.route.size();
    for (int q = p; q + 1 < n; ++q) {
        Leg old = S.legs[q];
        Leg L = earliest(P, S.route[q], S.route[q + 1], S.ready[q], limFor(old), old.tdep >= S.ready[q] ? old.arr : S.ready[q] + 40, NPER);
        if (L.ok && (!(old.tdep >= S.ready[q] + 1e-9) || L.arr < old.arr)) { L.exc = old.exc; S.legs[q] = L; }
        else if (!(old.tdep >= S.ready[q] + 1e-9)) {  // i vjetri s'vlen dhe s'u gjet i ri brenda 40 ditëve
            L = earliest(P, S.route[q], S.route[q + 1], S.ready[q], limFor(old), S.ready[q] + 200, NPER);
            if (!L.ok) { fprintf(stderr, "retime dështoi te %d\n", q); exit(3); }
            L.exc = old.exc; S.legs[q] = L;
        }
        S.ready[q + 1] = S.legs[q].arr;
    }
}

// Branch & Bound brenda dritares
struct WB { double best; std::vector<int> order; std::vector<Leg> legs; long nodes = 0; };
void dfs(int cur, double t, std::vector<int> &rem, int endT, std::vector<int> &ord, std::vector<Leg> &lg, WB &W) {
    W.nodes++;
    if (rem.empty()) {
        if (CX->dv_lb(cur, endT) > P.dv_max - DV_MARGIN) return;
        Leg L = earliest(P, cur, endT, t, P.dv_max - DV_MARGIN, W.best - 1e-6, NPER);
        if (L.ok && L.arr < W.best - 1e-6) { W.best = L.arr; W.order = ord; W.legs = lg; W.legs.push_back(L); }
        return;
    }
    for (size_t i = 0; i < rem.size(); ++i) {
        int c = rem[i];
        if (CX->dv_lb(cur, c) > P.dv_max - DV_MARGIN) continue;
        Leg L = earliest(P, cur, c, t, P.dv_max - DV_MARGIN, W.best - 1e-6, NPER);
        if (!L.ok) continue;
        rem.erase(rem.begin() + i); ord.push_back(c); lg.push_back(L);
        dfs(c, L.arr, rem, endT, ord, lg, W);
        lg.pop_back(); ord.pop_back(); rem.insert(rem.begin() + i, c);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: improve inst in.json out.json [k] [passes] [nper]\n"); return 1; }
    P.load(argv[1]);
    int K = argc > 4 ? atoi(argv[4]) : 5, passes = argc > 5 ? atoi(argv[5]) : 3; NPER = argc > 6 ? atoi(argv[6]) : 60;
    Ctx C; C.P = &P; CX = &C;
    // lexo x
    std::ifstream f(argv[2]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str();
    size_t a = s.find("\"x\":["), b = s.find("]", a);
    std::string body = s.substr(a + 5, b - a - 5); for (char &ch : body) if (ch == ',') ch = ' ';
    std::istringstream is(body); std::vector<double> x; double v; while (is >> v) x.push_back(v);
    int n = P.n(), L = n - 1;
    Sol S; S.route.resize(n); S.legs.resize(L); S.ready.assign(n, 0); S.ready[0] = P.t0;
    for (int k = 0; k < n; ++k) S.route[k] = (int)llround(x[2 * L + k]);
    for (int k = 0; k < L; ++k) {
        Leg &g = S.legs[k]; g.tdep = x[k]; g.tof = x[L + k]; g.arr = g.tdep + g.tof;
        g.dv = P.transfer(S.route[k], S.route[k + 1], g.tdep, g.tof); g.exc = g.dv > P.dv_max; g.ok = true;
        S.ready[k + 1] = g.arr;
    }
    double f0 = S.ready[n - 1];
    fprintf(stderr, "fillimi: %.6f ditë, N=%d, K=%d\n", f0, n, K);
    auto t0 = std::chrono::steady_clock::now();
    for (int pass = 0; pass < passes; ++pass) {
        int improved = 0; double before = S.ready[n - 1];
        for (int p = 0; p + K < n; ++p) {
            bool hasExc = false; for (int q = p; q < p + K; ++q) hasExc |= S.legs[q].exc;
            if (hasExc) continue;
            std::vector<int> rem(S.route.begin() + p + 1, S.route.begin() + p + K);
            WB W; W.best = S.ready[p + K];
            std::vector<int> ord; std::vector<Leg> lg;
            dfs(S.route[p], S.ready[p], rem, S.route[p + K], ord, lg, W);
            if (!W.order.empty() && W.best < S.ready[p + K] - 1e-4) {
                for (int i = 0; i < K - 1; ++i) S.route[p + 1 + i] = W.order[i];
                for (int i = 0; i < K; ++i) { S.legs[p + i] = W.legs[i]; S.legs[p + i].exc = false; S.ready[p + 1 + i] = W.legs[i].arr; }
                retime_from(S, p + K);
                improved++;
            }
            if (p % 100 == 0) fprintf(stderr, "  kalimi %d  p=%d/%d  f=%.4f  përmirësime=%d  (%.0f s)\n", pass, p, n, S.ready[n - 1], improved,
                                      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        fprintf(stderr, "kalimi %d: %.6f -> %.6f (%d përmirësime)\n", pass, before, S.ready[n - 1], improved);
        if (improved == 0) break;
    }
    FILE *o = fopen(argv[3], "w");
    fprintf(o, "{\"instance\":\"%s\",\"objective_days\":%.10f,\"x\":[", argv[1], S.ready[n - 1]);
    for (int k = 0; k < L; ++k) fprintf(o, "%.17g,", S.legs[k].tdep);
    for (int k = 0; k < L; ++k) fprintf(o, "%.17g,", S.legs[k].tof);
    for (int k = 0; k < n; ++k) fprintf(o, "%d%s", S.route[k], k < L ? "," : "");
    fprintf(o, "]}\n"); fclose(o);
    fprintf(stderr, "PËRFUNDIM: %.6f -> %.6f ditë\n", f0, S.ready[n - 1]);
}
