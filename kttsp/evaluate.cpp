// evaluate.cpp — llogarit ΔV e çdo transferimi të një vektori x (si compute_transfer zyrtar)
// dhe nxjerr v1 të zgjidhjes më të mirë Lambert, që verify.py ta kontrollojë me propagim të pavarur.
// Përdorimi: ./evaluate instance.kttsp x.txt   (x.txt: numrat e vektorit x të ndarë me hapësira)
#include "kttsp.hpp"
using namespace kttsp;
int main(int argc, char **argv) {
    Problem P; if (argc < 3 || !P.load(argv[1])) return 1;
    std::ifstream f(argv[2]); std::vector<double> x; double v; while (f >> v) x.push_back(v);
    int N = (int)(x.size() + 2) / 3, L = N - 1;
    for (int k = 0; k < L; ++k) {
        int a = (int)x[2 * L + k], b = (int)x[2 * L + k + 1];
        V3 v1{0, 0, 0};
        double dv = P.transfer(a, b, x[k], x[L + k], &v1);
        printf("%d %d %.17g %.17g %.17g %.17g %.17g %.17g\n", a, b, x[k], x[L + k], dv, v1.x, v1.y, v1.z);
    }
}
