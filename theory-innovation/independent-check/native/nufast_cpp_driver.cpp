#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

void Probability_Matter_LBL(double s12sq, double s13sq, double s23sq, double delta,
                            double Dmsq21, double Dmsq31, double L, double E,
                            double rho, double Ye, int N_Newton,
                            double (*probs_returned)[3][3]);

int main(int argc, char** argv) {
    if (argc != 14) {
        std::fprintf(stderr, "usage: nufast_cpp_driver L E rho Ye s12sq s13sq s23sq delta dm21 dm31 N_Newton n_repeat n_blocks\n");
        return 2;
    }
    double L = std::atof(argv[1]), E = std::atof(argv[2]), rho = std::atof(argv[3]), Ye = std::atof(argv[4]);
    double s12sq = std::atof(argv[5]), s13sq = std::atof(argv[6]), s23sq = std::atof(argv[7]);
    double delta = std::atof(argv[8]), dm21 = std::atof(argv[9]), dm31 = std::atof(argv[10]);
    int N_Newton = std::atoi(argv[11]);
    int n_repeat = std::atoi(argv[12]);
    int n_blocks = std::atoi(argv[13]);
    double P[3][3];
    volatile double sink = 0.0;
    std::vector<double> block_ns;
    block_ns.reserve(n_blocks);
    for (int block = 0; block < n_blocks; ++block) {
        auto start = std::chrono::steady_clock::now();
        for (int i = 0; i < n_repeat; ++i) {
            Probability_Matter_LBL(s12sq, s13sq, s23sq, delta, dm21, dm31, L, E, rho, Ye, N_Newton, &P);
            sink += P[0][0] + P[1][0];
        }
        auto end = std::chrono::steady_clock::now();
        double ns = std::chrono::duration<double, std::nano>(end - start).count() / n_repeat;
        block_ns.push_back(ns);
    }
    Probability_Matter_LBL(s12sq, s13sq, s23sq, delta, dm21, dm31, L, E, rho, Ye, N_Newton, &P);
    std::sort(block_ns.begin(), block_ns.end());
    double mean = 0.0;
    for (double x : block_ns) mean += x;
    mean /= block_ns.size();
    auto quantile = [&](double q) {
        double pos = q * (block_ns.size() - 1);
        size_t lo = static_cast<size_t>(std::floor(pos));
        size_t hi = static_cast<size_t>(std::ceil(pos));
        return block_ns[lo] + (block_ns[hi] - block_ns[lo]) * (pos - lo);
    };
    std::printf("method nufast_cpp_N%d\n", N_Newton);
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) std::printf("P %d %d %.17g\n", a, b, P[a][b]);
    std::printf("time_ns_median %.12g\n", quantile(0.5));
    std::printf("time_ns_mean %.12g\n", mean);
    std::printf("time_ns_p10 %.12g\n", quantile(0.1));
    std::printf("time_ns_p90 %.12g\n", quantile(0.9));
    std::printf("sink %.17g\n", (double)sink);
    return 0;
}
