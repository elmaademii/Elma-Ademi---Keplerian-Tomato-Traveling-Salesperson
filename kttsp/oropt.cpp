// oropt.cpp — Or-opt (zhvendosje e një domateje në pozicion tjetër) me rikohëzim ekzakt FIFO në dritare.
// Pranohet lëvizja vetëm nëse mbërritja në pikën e bashkimit është më e hershme => objektivi s'përkeqësohet kurrë.
// ./oropt inst in.json out.json nper minsave topq seconds
#include "ealib.hpp"
#include <chrono>
#include <algorithm>

static Problem P;
struct Sol { std::vector<int> r; std::vector<char> ex; std::vector<Leg> L; std::vector<double> ready; };

double limOf(bool e) { return e ? LIME : LIMN; }

// rikohëzon S nga pozicioni a deri në fund; kthen false nëse dështon
std::vector<int> succ; std::vector<Leg> succLeg;  // harku i vjetër i pranuar për çdo nyje
Leg legFor(int a, int b, double ready, bool ex) {
    if (succ[a] == b && succLeg[a].tdep >= ready - 1e-9) {
        Leg o = succLeg[a];
        Leg l = earliest(P, a, b, ready, limOf(ex), o.arr - 1e-6, NPER);
        return l.ok && l.arr < o.arr ? l : o;
    }
    return earliest(P, a, b, ready, limOf(ex), ready + 60, NPER);
}
void commit(const Sol &S) { for (size_t k = 0; k + 1 < S.r.size(); ++k) { succ[S.r[k]] = S.r[k + 1]; succLeg[S.r[k]] = S.L[k]; } }
bool retime_from(Sol &S, int a) {
    int n = S.r.size();
    for (int k = a; k + 1 < n; ++k) {
        Leg l = legFor(S.r[k], S.r[k + 1], S.ready[k], S.ex[k]);
        if (!l.ok) return false;
        S.L[k] = l; S.ready[k + 1] = l.arr;
    }
    return true;
}

double ang(int a, int b) { double c = dot(P.orb[a].W, P.orb[b].W); return std::acos(std::max(-1.0, std::min(1.0, c))); }
double ulat(int a, double t) { const Orbit &o = P.orb[a]; return o.argp + o.M0 + o.n * t * DAY2SEC; }

int main(int argc, char **argv) {
    P.load(argv[1]);
    NPER = atoi(argv[4]); double minsave = atof(argv[5]); int topq = atoi(argv[6]); double secs = atof(argv[7]);
    LIMN = 99.99; LIME = 599.9;
    std::ifstream f(argv[2]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str();
    size_t a0 = s.find("\"x\""); a0 = s.find("[", a0); size_t b0 = s.find("]", a0);
    std::string body = s.substr(a0 + 1, b0 - a0 - 1); for (char &c : body) if (c == ',') c = ' ';
    std::istringstream is(body); std::vector<double> x; double v; while (is >> v) x.push_back(v);
    int n = P.n(), Ln = n - 1;
    Sol S; S.r.resize(n); S.ex.resize(Ln); S.L.resize(Ln); S.ready.assign(n, 0);
    for (int k = 0; k < n; ++k) S.r[k] = llround(x[2 * Ln + k]);
    for (int k = 0; k < Ln; ++k) { S.ex[k] = P.transfer(S.r[k], S.r[k + 1], x[k], x[Ln + k]) > 100; }
    S.ready[0] = P.t0;
    succ.assign(n, -1); succLeg.resize(n);
    for (int k = 0; k < Ln; ++k) { Leg l; l.ok = true; l.tdep = x[k]; l.tof = x[Ln + k]; l.arr = x[k] + x[Ln + k]; S.L[k] = l; S.ready[k + 1] = l.arr; }
    commit(S);
    if (!retime_from(S, 0)) { fprintf(stderr, "retime fillestar dështoi\n"); return 1; }
    double f0 = S.ready[n - 1];
    fprintf(stderr, "fillimi: origjinal %.4f, rikohëzuar %.4f\n", x[Ln - 1] + x[2 * Ln - 1], f0);
    auto T0 = std::chrono::steady_clock::now();
    auto el = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(); };
    int acc = 0;
    for (int round = 0; round < 40 && el() < secs; ++round) {
        // kursimi nga heqja e çdo nyje
        std::vector<std::pair<double, int>> cand;
        for (int p = 1; p + 1 < n; ++p) {
            if (S.ex[p - 1] || S.ex[p]) continue;
            Leg d = earliest(P, S.r[p - 1], S.r[p + 1], S.ready[p - 1], LIMN, S.ready[p + 1] - minsave, NPER);
            if (d.ok) cand.push_back({S.ready[p + 1] - d.arr, S.r[p]});
        }
        // nyja e fundit
        cand.push_back({S.ready[n - 1] - S.ready[n - 2], S.r[n - 1]});
        std::sort(cand.rbegin(), cand.rend());
        fprintf(stderr, "raundi %d: %zu kandidatë (kursimi max %.3f)  f=%.4f  t=%.0fs\n", round, cand.size(), cand.empty() ? 0 : cand[0].first, S.ready[n - 1], el());
        int accR = 0;
        for (auto &cv : cand) {
            if (el() > secs) break;
            int node = cv.second; double save = cv.first;
            int p = std::find(S.r.begin(), S.r.end(), node) - S.r.begin();
            if (p == 0) continue;
            if (p < n - 1 && (S.ex[p - 1] || S.ex[p])) continue;
            if (p == n - 1 && S.ex[p - 1]) continue;
            // pozicionet e futjes: ndërmjet q dhe q+1
            std::vector<std::pair<double, int>> qs;
            for (int q = 0; q + 1 < n; ++q) {
                if (q == p || q == p - 1) continue;
                if (S.ex[q]) continue;
                int A = S.r[q], B = S.r[q + 1];
                if (A == node || B == node) continue;
                if (std::fabs(P.orb[A].a - P.orb[node].a) > 0.2 * P.orb[node].a) continue;
                double v = std::sqrt(MU / P.orb[node].a);
                if (2 * v * std::sin(ang(A, node) / 2) > 95 || 2 * v * std::sin(ang(node, B) / 2) > 95) continue;
                double t = S.ready[q];
                double d1 = std::fabs(std::remainder(ulat(node, t) - ulat(A, t), 2 * PI));
                double d2 = std::fabs(std::remainder(ulat(B, t) - ulat(node, t), 2 * PI));
                double d0 = std::fabs(std::remainder(ulat(B, t) - ulat(A, t), 2 * PI));
                qs.push_back({d1 + d2 - d0 + 3 * (ang(A, node) + ang(node, B) - ang(A, B)), q});
            }
            std::sort(qs.begin(), qs.end());
            if ((int)qs.size() > topq) qs.resize(topq);
            bool done = false;
            for (auto &qq : qs) {
                int q = qq.second;
                Sol T = S;
                // ndërto renditjen e re
                T.r.erase(T.r.begin() + p); T.ex.erase(T.ex.begin() + (p < n - 1 ? p : p - 1));
                int qi = q < p ? q : q - 1;  // indeksi i A pas heqjes
                T.r.insert(T.r.begin() + qi + 1, node); T.ex.insert(T.ex.begin() + qi + 1, 0);
                // ex: legu qi (A->node) dhe qi+1 (node->B) normalë; legu p-1 (pas heqjes) normal
                T.ex[qi] = 0;
                if (p < n - 1) { int lp = q < p ? p : p - 1; (void)lp; }
                int lo = std::min(qi, p - 1), hi;
                // pika e bashkimit: nyja pas dritares
                int join; double oldt;
                if (q < p) { hi = p; join = p + 1 < n ? p + 1 : -1; }
                else { hi = q + 1; join = q + 1; }
                // rikohëzim në dritare me prerje
                bool ok = true;
                for (int k = lo; k < (join < 0 ? n - 1 : join); ++k) {
                    Leg l = legFor(T.r[k], T.r[k + 1], T.ready[k], T.ex[k]);
                    if (!l.ok) { ok = false; break; }
                    T.L[k] = l; T.ready[k + 1] = l.arr;
                    // prerje: nëse nyja T.r[k+1] mbërrin shumë më vonë se në S
                    int nodeK = T.r[k + 1]; int ps = std::find(S.r.begin() + std::max(0, k - 2), S.r.begin() + std::min(n, k + 3), nodeK) - S.r.begin();
                    if (nodeK != node && ps < n && S.r[ps] == nodeK && l.arr > S.ready[ps] + save + 0.05) { ok = false; break; }
                }
                if (!ok) continue;
                double newt = join < 0 ? T.ready[n - 1] : T.ready[join];
                oldt = join < 0 ? S.ready[n - 1] : S.ready[join];
                if (newt < oldt - 1e-4) {
                    if (join >= 0 && !retime_from(T, join)) continue;
                    if (T.ready[n - 1] > S.ready[n - 1] + 1e-9) continue;
                    S = T; commit(S); acc++; accR++; done = true;
                    fprintf(stderr, "  ✓ nyja %d: %d -> pas %d, bashkimi %.4f -> %.4f, f=%.4f\n", node, p, q, oldt, newt, S.ready[n - 1]);
                    break;
                }
            }
            (void)done;
        }
        if (!accR) break;
    }
    fprintf(stderr, "PËRFUNDIM: %.6f -> %.6f (%d lëvizje)\n", f0, S.ready[n - 1], acc);
    FILE *o = fopen(argv[3], "w");
    fprintf(o, "{\"objective_days\":%.10f,\"x\":[", S.ready[n - 1]);
    for (int k = 0; k < Ln; ++k) fprintf(o, "%.17g,", S.L[k].tdep);
    for (int k = 0; k < Ln; ++k) fprintf(o, "%.17g,", S.L[k].tof);
    for (int k = 0; k < n; ++k) fprintf(o, "%d%s", S.r[k], k < Ln ? "," : "");
    fprintf(o, "]}\n"); fclose(o);
}
