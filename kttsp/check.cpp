// check.cpp — kontrollues i vlefshmërisë (pa Python), sipas kodit zyrtar të ESA-s.
// Përdorimi: ./check instanca.kttsp zgjidhja.json   -> printon "VALID <objektivi>" ose "INVALID <arsyeja>"
#include "kttsp.hpp"
#include <algorithm>
using namespace kttsp;
int main(int argc, char **argv) {
    Problem P; if (argc < 3 || !P.load(argv[1])) { printf("INVALID lexim\n"); return 1; }
    std::ifstream f(argv[2]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str();
    size_t a = s.find("\"x\":["), b = s.find("]", a);
    if (a == std::string::npos) { printf("INVALID pa x\n"); return 1; }
    std::string body = s.substr(a + 5, b - a - 5); for (char &c : body) if (c == ',') c = ' ';
    std::istringstream is(body); std::vector<double> x; double v; while (is >> v) x.push_back(v);
    int n = P.n(), L = n - 1;
    if ((int)x.size() != 3 * n - 2) { printf("INVALID gjatesia\n"); return 1; }
    std::vector<int> r(n); for (int k = 0; k < n; ++k) r[k] = (int)llround(x[2 * L + k]);
    std::vector<int> srt = r; std::sort(srt.begin(), srt.end());
    for (int k = 0; k < n; ++k) if (srt[k] != k) { printf("INVALID permutacioni\n"); return 1; }
    if (x[0] < P.t0) { printf("INVALID t1<t0\n"); return 1; }
    int exc = 0;
    for (int k = 0; k < L; ++k) {
        double t = x[k], tof = x[L + k];
        if (tof < P.min_tof) { printf("INVALID tof<min te %d\n", k); return 1; }
        if (k + 1 < L && t + tof > x[k + 1]) { printf("INVALID kohet te %d\n", k); return 1; }
        double dv = P.transfer(r[k], r[k + 1], t, tof);
        if (!(dv <= P.dv_exc)) { printf("INVALID dv=%.2f te %d\n", dv, k); return 1; }
        if (dv > P.dv_max) exc++;
    }
    if (exc > P.n_exc) { printf("INVALID %d exceptions\n", exc); return 1; }
    double fobj = x[L - 1] + x[2 * L - 1];
    if (fobj > P.max_time) { printf("INVALID > t_max\n"); return 1; }
    printf("VALID %.6f\n", fobj);
    return 0;
}
