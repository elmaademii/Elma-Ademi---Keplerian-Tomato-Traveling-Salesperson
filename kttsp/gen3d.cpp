// gen3d.cpp — krijon të dhënat JSON për kttsp_3d.html nga një zgjidhje: ./gen3d inst.kttsp sol.json ds > out.json
#include "kttsp.hpp"
using namespace kttsp;
static V3 acc(V3 r) { double R = norm(r); return (-MU / (R * R * R)) * r; }
int main(int argc, char **argv) {
    Problem P; P.load(argv[1]); double ds = atof(argv[3]);
    std::ifstream f(argv[2]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str();
    size_t a0 = s.find("\"x\""); a0 = s.find("[", a0); size_t b0 = s.find("]", a0);
    std::string body = s.substr(a0 + 1, b0 - a0 - 1); for (char &c : body) if (c == ',') c = ' ';
    std::istringstream is(body); std::vector<double> x; double v; while (is >> v) x.push_back(v);
    int n = P.n(), L = n - 1; std::vector<int> r(n); for (int k = 0; k < n; ++k) r[k] = llround(x[2 * L + k]);
    std::vector<double> T; std::vector<V3> Pp; std::vector<std::string> legs;
    auto push = [&](double t, V3 p) { T.push_back(t); Pp.push_back(p); };
    double tprev = 0;
    for (int k = 0; k < L; ++k) {
        int i = r[k], j = r[k + 1]; double td = x[k], tf = x[L + k];
        // pritja te domatja i
        int nw = std::max(1, (int)std::ceil((td - tprev) / ds));
        for (int q = 0; q < nw; ++q) { double t = tprev + (td - tprev) * q / nw; V3 rr, vv; P.orb[i].eph(t, rr, vv); push(t, rr); }
        int kstart = T.size();
        // harku Lambert me ΔV minimale
        V3 r1, v1i, r2, v2j; P.orb[i].eph(td, r1, v1i); P.orb[j].eph(td + tf, r2, v2j);
        double best = 1e18; V3 bv1{0, 0, 0};
        for (int cw = 0; cw < 2; ++cw) {
            Lambert lp; V3 V1[64], V2[64]; int m = lp.solve(r1, r2, tf * DAY2SEC, cw, 20, V1, V2);
            for (int q = 0; q < m; ++q) { double d = norm(V1[q] - v1i) + norm(V2[q] - v2j); if (d < best) { best = d; bv1 = V1[q]; } }
        }
        // propagim RK4
        int ns = std::max(4, (int)std::ceil(tf / ds)); double H = tf * DAY2SEC / ns; V3 rr = r1, vv = bv1;
        push(td, rr);
        for (int q = 1; q <= ns; ++q) {
            int sub = std::max(1, (int)std::ceil(H / 20.0)); double h = H / sub;
            for (int u = 0; u < sub; ++u) {
                V3 k1r = vv, k1v = acc(rr); V3 k2r = vv + (h / 2) * k1v, k2v = acc(rr + (h / 2) * k1r);
                V3 k3r = vv + (h / 2) * k2v, k3v = acc(rr + (h / 2) * k2r); V3 k4r = vv + h * k3v, k4v = acc(rr + h * k3r);
                rr = rr + (h / 6) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r); vv = vv + (h / 6) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
            }
            push(td + tf * q / ns, q == ns ? r2 : rr);
        }
        char buf[200]; snprintf(buf, sizeof buf, "[%d,%d,%.5f,%.5f,%.1f,%d]", i, j, td, td + tf, best, kstart); legs.push_back(buf);
        tprev = td + tf;
    }
    printf("{\"el\":[");
    for (int k = 0; k < n; ++k) { const Orbit &o = P.orb[k]; printf("%s[%.10g,%.10g,%.10g,%.10g,%.10g,%.10g]", k ? "," : "", o.a / 1e6, o.e, o.inc, o.raan, o.argp, o.M0); }
    printf("],\"order\":["); for (int k = 0; k < n; ++k) printf("%s%d", k ? "," : "", r[k]);
    printf("],\"t\":["); for (size_t k = 0; k < T.size(); ++k) printf("%s%.5f", k ? "," : "", T[k]);
    printf("],\"p\":["); for (size_t k = 0; k < Pp.size(); ++k) printf("%s%.3f,%.3f,%.3f", k ? "," : "", Pp[k].x / 1e6, Pp[k].y / 1e6, Pp[k].z / 1e6);
    printf("],\"legs\":["); for (size_t k = 0; k < legs.size(); ++k) printf("%s%s", k ? "," : "", legs[k].c_str());
    printf("],\"f\":%.3f}", x[L - 1] + x[2 * L - 1]);
}
