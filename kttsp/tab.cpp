// tab.cpp — tabelë Earliest-Arrival për çiftet normale (ΔV<=lim) në rrjetë kohore.
// ./tab inst out.bin g Tmax tofmax lim
#include "kttsp.hpp"
#include <thread>
#include <atomic>
using namespace kttsp;
int main(int argc, char **argv) {
    Problem P; P.load(argv[1]);
    double g = atof(argv[3]), Tmax = atof(argv[4]), tofmax = atof(argv[5]), lim = atof(argv[6]); double tofL = argc > 7 ? atof(argv[7]) : tofmax;
    int n = P.n(), NT = (int)(Tmax / g) + 1;
    std::vector<std::pair<int, int>> pairs;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) {
        double ra = P.orb[i].a, rb = P.orb[j].a;
        double c = dot(P.orb[i].W, P.orb[j].W); double ang = std::acos(std::max(-1.0, std::min(1.0, c)));
        bool cross = std::fabs(ra - rb) / std::max(ra, rb) > 0.3;
        if (cross) { if (lim < 200 || ang > 30 * PI / 180) continue; }
        else { double v = std::sqrt(MU / std::max(ra, rb)); if (0.9 * 2 * v * std::sin(ang / 2) > lim) continue; if (lim > 200 && ang < 5 * PI / 180) continue; }
        pairs.push_back({i, j});
    }
    fprintf(stderr, "%zu pairs, NT=%d\n", pairs.size(), NT);
    std::vector<float> arr(pairs.size() * (size_t)NT), tof(pairs.size() * (size_t)NT);
    std::atomic<size_t> nx{0};
    int nth = std::thread::hardware_concurrency();
    auto work = [&]() {
        Problem Pl = P;
        while (true) {
            size_t p = nx++; if (p >= pairs.size()) break;
            int i = pairs[p].first, j = pairs[p].second;
            double h = lim > 200 ? std::max(P.orb[i].period_days, P.orb[j].period_days) / 60 : std::min(g, std::min(P.orb[i].period_days, P.orb[j].period_days) / 60);
            std::vector<double> a(NT), tf(NT);
            for (int k = 0; k < NT; ++k) {
                double td = k * g; a[k] = INF; tf[k] = 0;
                double fm = (P.orb[i].a < 1e7 && P.orb[j].a < 1e7) ? tofL : tofmax;
                for (double f = P.min_tof + 1e-7; f <= fm; f += h) {
                    if (Pl.transfer(i, j, td, f) <= lim) { a[k] = td + f; tf[k] = f; break; }
                }
            }
            // suffix min
            double best = INF, bt = 0;
            for (int k = NT - 1; k >= 0; --k) {
                if (a[k] <= best) { best = a[k]; bt = tf[k]; }
                arr[p * NT + k] = best; tof[p * NT + k] = bt;
            }
            if (p % 20 == 0) fprintf(stderr, ".");
        }
    };
    std::vector<std::thread> th; for (int k = 0; k < nth; ++k) th.emplace_back(work); for (auto &t : th) t.join();
    FILE *f = fopen(argv[2], "wb");
    int np = pairs.size(); fwrite(&n, 4, 1, f); fwrite(&np, 4, 1, f); fwrite(&NT, 4, 1, f); fwrite(&g, 8, 1, f);
    for (auto &pr : pairs) { fwrite(&pr.first, 4, 1, f); fwrite(&pr.second, 4, 1, f); }
    fwrite(arr.data(), 4, arr.size(), f); fwrite(tof.data(), 4, tof.size(), f); fclose(f);
    fprintf(stderr, "\ndone\n");
}
