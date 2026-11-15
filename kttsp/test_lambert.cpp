// Teston zgjidhësin Lambert: shkruan raste të rastësishme (r1, r2, tof, v1 të çdo zgjidhjeje)
// që test_lambert.py i propagon në mënyrë të pavarur.
#include "kttsp.hpp"
#include <random>
using namespace kttsp;
int main() {
    std::mt19937 g(1);
    std::uniform_real_distribution<double> U(-1, 1), R(3.5e6, 1.6e7), Tf(0.002, 30.0);
    Lambert L; V3 v1[41], v2[41];
    printf("[\n");
    for (int c = 0; c < 300; ++c) {
        V3 a{U(g), U(g), U(g)}, b{U(g), U(g), U(g)};
        V3 r1 = (R(g) / norm(a)) * a, r2 = (R(g) / norm(b)) * b;
        double tof = Tf(g) * DAY2SEC; bool cw = c % 2;
        int ns = L.solve(r1, r2, tof, cw, 20, v1, v2);
        for (int k = 0; k < ns; ++k)
            printf("%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d]",
                   (c || k) ? ",\n" : "", r1.x, r1.y, r1.z, r2.x, r2.y, r2.z, tof, v1[k].x, v1[k].y, v1[k].z,
                   v2[k].x, v2[k].y, v2[k].z, k);
    }
    printf("\n]\n");
}
