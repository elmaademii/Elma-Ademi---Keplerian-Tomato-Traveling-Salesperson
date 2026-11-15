// kttsp.hpp — Fizika e problemit KTTSP (SpOC 4):
//   * efemeridat Kepleriane të domateve (si pykep 2.x planet.keplerian, elementi i 6-të = anomalia mesatare M)
//   * zgjidhësi Lambert multi-revolucion i Izzo (2015), port i drejtpërdrejtë i pykep::lambert_problem
//   * compute_transfer(i, j, t, tof) identik me utils_users.py (min ΔV mbi cw∈{F,T}, deri 20 revolucione)
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <limits>

namespace kttsp {

constexpr double MU = 4.904869500000000e12;   // MU_MOON [m^3/s^2]
constexpr double DAY2SEC = 86400.0;
constexpr double PI = 3.14159265358979323846;
constexpr double INF = std::numeric_limits<double>::infinity();

struct V3 { double x, y, z; };
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator*(double s, V3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double norm(V3 a) { return std::sqrt(dot(a, a)); }
inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

// ---------------------------------------------------------------- Orbita / efemerida
struct Orbit {
    double a, e, inc, raan, argp, M0;  // elementet e skedarit
    double n;                           // lëvizja mesatare [rad/s]
    double period_days;
    V3 P, Q, W;                         // boshtet perifokale në kornizën inerciale
    void init() {
        n = std::sqrt(MU / (a * a * a));
        period_days = 2 * PI / n / DAY2SEC;
        double cO = std::cos(raan), sO = std::sin(raan), ci = std::cos(inc), si = std::sin(inc);
        double cw = std::cos(argp), sw = std::sin(argp);
        P = {cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si};
        Q = {-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si};
        W = {sO * si, -cO * si, ci};
    }
    // pozicioni/shpejtësia në kohën t [ditë], O(1) (Newton për ekuacionin e Keplerit, e<0.01)
    void eph(double t, V3 &r, V3 &v) const {
        double M = std::fmod(M0 + n * t * DAY2SEC, 2 * PI);
        double E = M;
        for (int k = 0; k < 30; ++k) {
            double f = E - e * std::sin(E) - M, d = 1 - e * std::cos(E);
            double dE = f / d; E -= dE;
            if (std::fabs(dE) < 1e-15) break;
        }
        double cE = std::cos(E), sE = std::sin(E), b = std::sqrt(1 - e * e);
        double xp = a * (cE - e), yp = a * b * sE;
        double rr = a * (1 - e * cE);
        double k = std::sqrt(MU * a) / rr;
        double vxp = -k * sE, vyp = k * b * cE;
        r = xp * P + yp * Q;
        v = vxp * P + vyp * Q;
    }
};

// ---------------------------------------------------------------- Lambert (Izzo 2015, si pykep)
class Lambert {
public:
    // Kthen numrin e zgjidhjeve; v1[], v2[] mbushen (max 2*20+1 = 41)
    int solve(const V3 &r1, const V3 &r2, double tof, bool cw, int multi_revs, V3 *v1, V3 *v2) {
        if (!(tof > 0)) return 0;  // pykep hedh përjashtim -> injorohet
        double c = norm(r2 - r1), R1 = norm(r1), R2 = norm(r2);
        s = (c + R1 + R2) / 2.0;
        V3 ir1 = (1.0 / R1) * r1, ir2 = (1.0 / R2) * r2;
        V3 ih = cross(ir1, ir2); ih = (1.0 / norm(ih)) * ih;
        double lambda2 = 1.0 - c / s;
        lambda = std::sqrt(lambda2);
        V3 it1, it2;
        if (ih.z < 0.0) { lambda = -lambda; it1 = cross(ir1, ih); it2 = cross(ir2, ih); }
        else { it1 = cross(ih, ir1); it2 = cross(ih, ir2); }
        it1 = (1.0 / norm(it1)) * it1; it2 = (1.0 / norm(it2)) * it2;
        if (cw) { lambda = -lambda; it1 = -1.0 * it1; it2 = -1.0 * it2; }
        double lambda3 = lambda * lambda2;
        double T = std::sqrt(2.0 * MU / s / s / s) * tof;
        int Nmax = (int)(T / PI);
        double T00 = std::acos(lambda) + lambda * std::sqrt(1.0 - lambda2);
        double T0 = T00 + Nmax * PI;
        double T1 = 2.0 / 3.0 * (1.0 - lambda3), DT = 0, DDT = 0, DDDT = 0;
        if (Nmax > 0 && T < T0) {
            int it = 0; double err = 1.0, T_min = T0, x_old = 0.0, x_new = 0.0;
            while (true) {
                dTdx(DT, DDT, DDDT, x_old, T_min);
                if (DT != 0.0) x_new = x_old - DT * DDT / (DDT * DDT - DT * DDDT / 2.0);
                err = std::fabs(x_old - x_new);
                if (err < 1e-13 || it > 12) break;
                x2tof(T_min, x_new, Nmax);
                x_old = x_new; it++;
            }
            if (T_min > T) Nmax -= 1;
        }
        if (multi_revs < Nmax) Nmax = multi_revs;
        int nsol = 2 * Nmax + 1;
        double x[41];
        // revolucion zero
        if (T >= T00) x[0] = -(T - T00) / (T - T00 + 4);
        else if (T <= T1) x[0] = T1 * (T1 - T) / (2.0 / 5.0 * (1 - lambda2 * lambda3) * T) + 1;
        else x[0] = std::pow(T / T00, 0.69314718055994529 / std::log(T1 / T00)) - 1.0;
        householder(T, x[0], 0, 1e-5, 15);
        for (int i = 1; i <= Nmax; ++i) {
            double tmp = std::pow((i * PI + PI) / (8.0 * T), 2.0 / 3.0);
            x[2 * i - 1] = (tmp - 1) / (tmp + 1);
            householder(T, x[2 * i - 1], i, 1e-8, 15);
            tmp = std::pow((8.0 * T) / (i * PI), 2.0 / 3.0);
            x[2 * i] = (tmp - 1) / (tmp + 1);
            householder(T, x[2 * i], i, 1e-8, 15);
        }
        double gamma = std::sqrt(MU * s / 2.0), rho = (R1 - R2) / c, sigma = std::sqrt(1 - rho * rho);
        for (int i = 0; i < nsol; ++i) {
            double y = std::sqrt(1.0 - lambda2 + lambda2 * x[i] * x[i]);
            double vr1 = gamma * ((lambda * y - x[i]) - rho * (lambda * y + x[i])) / R1;
            double vr2 = -gamma * ((lambda * y - x[i]) + rho * (lambda * y + x[i])) / R2;
            double vt = gamma * sigma * (y + lambda * x[i]);
            v1[i] = vr1 * ir1 + (vt / R1) * it1;
            v2[i] = vr2 * ir2 + (vt / R2) * it2;
        }
        return nsol;
    }

private:
    double lambda = 0, s = 0;
    void dTdx(double &DT, double &DDT, double &DDDT, double x, double T) const {
        double l2 = lambda * lambda, l3 = l2 * lambda;
        double umx2 = 1.0 - x * x, y = std::sqrt(1.0 - l2 * umx2), y2 = y * y, y3 = y2 * y;
        DT = 1.0 / umx2 * (3.0 * T * x - 2.0 + 2.0 * l3 * x / y);
        DDT = 1.0 / umx2 * (3.0 * T + 5.0 * x * DT + 2.0 * (1.0 - l2) * l3 / y3);
        DDDT = 1.0 / umx2 * (7.0 * x * DDT + 8.0 * DT - 6.0 * (1.0 - l2) * l2 * l3 * x / y3 / y2);
    }
    static double hypergeometricF(double z, double tol) {
        double Sj = 1.0, Cj = 1.0, err = 1.0; int j = 0;
        while (err > tol) {
            double Cj1 = Cj * (3.0 + j) * (1.0 + j) / (2.5 + j) * z / (j + 1);
            Sj += Cj1; err = std::fabs(Cj1); Cj = Cj1; j++;
            if (j > 1000) break;
        }
        return Sj;
    }
    void x2tof2(double &tof, double x, int N) const {
        double a = 1.0 / (1.0 - x * x);
        if (a > 0) {
            double alfa = 2.0 * std::acos(x), beta = 2.0 * std::asin(std::sqrt(lambda * lambda / a));
            if (lambda < 0.0) beta = -beta;
            tof = (a * std::sqrt(a) * ((alfa - std::sin(alfa)) - (beta - std::sin(beta)) + 2.0 * PI * N)) / 2.0;
        } else {
            double alfa = 2.0 * std::acosh(x), beta = 2.0 * std::asinh(std::sqrt(-lambda * lambda / a));
            if (lambda < 0.0) beta = -beta;
            tof = (-a * std::sqrt(-a) * ((beta - std::sinh(beta)) - (alfa - std::sinh(alfa))) / 2.0);
        }
    }
    void x2tof(double &tof, double x, int N) const {
        const double battin = 0.01, lagrange = 0.2;
        double dist = std::fabs(x - 1);
        if (dist < lagrange && dist > battin) { x2tof2(tof, x, N); return; }
        double K = lambda * lambda, E = x * x - 1.0, rho = std::fabs(E), z = std::sqrt(1 + K * E);
        if (dist < battin) {
            double eta = z - lambda * x, S1 = 0.5 * (1.0 - lambda - x * eta);
            double Q = 4.0 / 3.0 * hypergeometricF(S1, 1e-11);
            tof = (eta * eta * eta * Q + 4.0 * lambda * eta) / 2.0 + N * PI / std::pow(rho, 1.5);
        } else {
            double y = std::sqrt(rho), g = x * z - lambda * E, d;
            if (E < 0) d = N * PI + std::acos(g);
            else { double f = y * (z - lambda * x); d = std::log(f + g); }
            tof = (x - lambda * z - d / y) / E;
        }
    }
    int householder(double T, double &x0, int N, double eps, int iter_max) const {
        int it = 0; double err = 1.0, tof = 0, DT = 0, DDT = 0, DDDT = 0;
        while (err > eps && it < iter_max) {
            x2tof(tof, x0, N); dTdx(DT, DDT, DDDT, x0, tof);
            double delta = tof - T, DT2 = DT * DT;
            double xnew = x0 - delta * (DT2 - delta * DDT / 2.0) / (DT * (DT2 - delta * DDT) + DDDT * delta * delta / 6.0);
            err = std::fabs(x0 - xnew); x0 = xnew; it++;
        }
        return it;
    }
};

// ---------------------------------------------------------------- Instanca
struct Problem {
    double t0 = 0, min_tof = 0, max_time = 0, dv_max = 0, dv_exc = 0; int n_exc = 0;
    std::vector<Orbit> orb;
    int max_revs = 20;
    long long n_lambert = 0;  // numërues për analizën empirike të kompleksitetit

    bool load(const std::string &fn) {
        std::ifstream f(fn); if (!f) return false;
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == 'c') continue;
            std::istringstream ss(line);
            if (line[0] == 'p') { std::string p, k; double ne; ss >> p >> k >> t0 >> min_tof >> max_time >> dv_max >> dv_exc >> ne; n_exc = (int)ne; continue; }
            Orbit o; ss >> o.a >> o.e >> o.inc >> o.raan >> o.argp >> o.M0;
            if (ss) { o.init(); orb.push_back(o); }
        }
        return !orb.empty();
    }
    int n() const { return (int)orb.size(); }

    // ΔV i transferimit, identik me TomatoProblem.compute_transfer. Kompleksiteti O(R), R = nr. revolucioneve (≤20)
    double transfer(int i, int j, double t_start, double tof, V3 *v1_best = nullptr) {
        ++n_lambert;
        V3 ri, vi, rj, vj;
        orb[i].eph(t_start, ri, vi);
        orb[j].eph(t_start + tof, rj, vj);
        double best = INF;
        V3 v1[41], v2[41];
        Lambert L;
        for (int cw = 0; cw < 2; ++cw) {
            int ns = L.solve(ri, rj, tof * DAY2SEC, cw == 1, max_revs, v1, v2);
            for (int k = 0; k < ns; ++k) {
                double dv = norm(v1[k] - vi) + norm(v2[k] - vj);
                if (dv < best) { best = dv; if (v1_best) *v1_best = v1[k]; }  // NaN injorohet si në Python
            }
        }
        return best;
    }
};

}  // namespace kttsp
