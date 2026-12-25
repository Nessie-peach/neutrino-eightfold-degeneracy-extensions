#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>

using cd = std::complex<double>;

struct DMPTerms {
    double lam[3];
    cd U[3][3];
    double eps;
    double dme2;
    double spsi;
    double cpsi;
    double sdiff;
    double cdiff;
};

static double clamp_nonneg(double x) { return x > 0.0 ? x : 0.0; }

DMPTerms dmp_terms(double s12sq, double s13sq, double s23sq, double delta,
                   double dm21, double dm31, double E, double rho, double Ye,
                   double matter_const, bool anti) {
    const double c12sq = 1.0 - s12sq;
    const double c13sq = 1.0 - s13sq;
    const double c23sq = 1.0 - s23sq;
    const double s12 = std::sqrt(s12sq), c12 = std::sqrt(c12sq);
    const double s13 = std::sqrt(s13sq), c13 = std::sqrt(c13sq);
    const double s23 = std::sqrt(s23sq), c23 = std::sqrt(c23sq);
    const double dme2 = dm31 - s12sq * dm21;
    const double eps = dm21 / dme2;
    double a = matter_const * Ye * rho * E;
    if (anti) { a = -a; delta = -delta; }
    const double la = a + (s13sq + eps * s12sq) * dme2;
    const double l0 = eps * c12sq * dme2;
    const double lc = (c13sq + eps * s12sq) * dme2;
    const double root = std::sqrt((lc - la) * (lc - la) + 4.0 * (s13 * c13 * dme2) * (s13 * c13 * dme2));
    const double sgn = dme2 > 0.0 ? 1.0 : -1.0;
    const double lm = 0.5 * ((la + lc) - sgn * root);
    const double lp = 0.5 * ((la + lc) + sgn * root);
    const double sphi = std::sqrt(clamp_nonneg((lp - lc) / (lp - lm)));
    const double cphi = std::sqrt(clamp_nonneg((lc - lm) / (lp - lm)));
    const double cdiff = cphi * c13 + sphi * s13;
    const double sdiff = sphi * c13 - cphi * s13;
    const double dl21 = std::sqrt((l0 - lm) * (l0 - lm) + 4.0 * (eps * cdiff * s12 * c12 * dme2) * (eps * cdiff * s12 * c12 * dme2));
    const double l1 = 0.5 * (l0 + lm - dl21);
    const double l2 = 0.5 * (l0 + lm + dl21);
    const double l3 = lp;
    const double spsi = std::sqrt(clamp_nonneg((l2 - l0) / dl21));
    const double cpsi = std::sqrt(clamp_nonneg((l0 - l1) / dl21));
    const cd ep = std::exp(cd(0.0, delta));
    const cd em = std::exp(cd(0.0, -delta));
    cd u23[3][3] = {{1.0, 0.0, 0.0}, {0.0, c23, s23 * ep}, {0.0, -s23 * em, c23}};
    cd u13[3][3] = {{cphi, 0.0, sphi}, {0.0, 1.0, 0.0}, {-sphi, 0.0, cphi}};
    cd u12[3][3] = {{cpsi, spsi, 0.0}, {-spsi, cpsi, 0.0}, {0.0, 0.0, 1.0}};
    DMPTerms t;
    t.lam[0] = l1; t.lam[1] = l2; t.lam[2] = l3;
    t.eps = eps; t.dme2 = dme2; t.spsi = spsi; t.cpsi = cpsi; t.sdiff = sdiff; t.cdiff = cdiff;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            cd sum = 0.0;
            for (int k = 0; k < 3; ++k) {
                cd sum13 = 0.0;
                for (int l = 0; l < 3; ++l) sum13 += u13[k][l] * u12[l][j];
                sum += u23[i][k] * sum13;
            }
            t.U[i][j] = sum;
        }
    }
    return t;
}

void dmp_probabilities(const double* params, double L, double E, double phase_const_2,
                       int order, bool anti, double P[3][3]) {
    const double s12sq = params[0], s13sq = params[1], s23sq = params[2], delta = params[3];
    const double dm21 = params[4], dm31 = params[5];
    const double rho = params[6], Ye = params[7], matter_const = params[8];
    DMPTerms t = dmp_terms(s12sq, s13sq, s23sq, delta, dm21, dm31, E, rho, Ye, matter_const, anti);
    cd V[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) V[i][j] = t.U[i][j];
    if (order >= 1) {
        const double epsp = t.sdiff * std::sqrt(s12sq * (1.0 - s12sq)) * t.eps;
        const double dl31 = t.lam[2] - t.lam[0];
        const double dl32 = t.lam[2] - t.lam[1];
        cd W1[3][3] = {
            {0.0, 0.0, -epsp * t.dme2 * t.spsi / dl31},
            {0.0, 0.0,  epsp * t.dme2 * t.cpsi / dl32},
            { epsp * t.dme2 * t.spsi / dl31, -epsp * t.dme2 * t.cpsi / dl32, 0.0}
        };
        cd Vtmp[3][3];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                Vtmp[i][j] = V[i][j];
                for (int k = 0; k < 3; ++k) Vtmp[i][j] += t.U[i][k] * W1[k][j];
            }
        }
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) V[i][j] = Vtmp[i][j];
    }
    const double phase = phase_const_2 * L / E;
    cd phasefac[3];
    for (int i = 0; i < 3; ++i) phasefac[i] = std::exp(cd(0.0, -phase * t.lam[i]));
    cd S[3][3];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            cd sum = 0.0;
            for (int i = 0; i < 3; ++i) sum += V[a][i] * phasefac[i] * std::conj(V[b][i]);
            S[a][b] = sum;
        }
    }
    for (int alpha = 0; alpha < 3; ++alpha)
        for (int beta = 0; beta < 3; ++beta)
            P[alpha][beta] = std::norm(S[beta][alpha]);
}

int main(int argc, char** argv) {
    if (argc != 17) {
        std::fprintf(stderr, "usage: dmp_native L E rho Ye s12sq s13sq s23sq delta dm21 dm31 anti order phase2 matter n_repeat n_blocks\n");
        return 2;
    }
    double L = std::atof(argv[1]), E = std::atof(argv[2]), rho = std::atof(argv[3]), Ye = std::atof(argv[4]);
    double params[9];
    params[0] = std::atof(argv[5]); params[1] = std::atof(argv[6]); params[2] = std::atof(argv[7]);
    params[3] = std::atof(argv[8]); params[4] = std::atof(argv[9]); params[5] = std::atof(argv[10]);
    params[6] = rho; params[7] = Ye; params[8] = std::atof(argv[14]);
    int anti = std::atoi(argv[11]);
    int order = std::atoi(argv[12]);
    double phase2 = std::atof(argv[13]);
    int n_repeat = std::atoi(argv[15]);
    int n_blocks = std::atoi(argv[16]);
    double P[3][3];
    volatile double sink = 0.0;
    std::vector<double> block_ns;
    block_ns.reserve(n_blocks);
    for (int block = 0; block < n_blocks; ++block) {
        auto start = std::chrono::steady_clock::now();
        for (int i = 0; i < n_repeat; ++i) {
            dmp_probabilities(params, L, E, phase2, order, anti != 0, P);
            sink += P[0][0] + P[1][0];
        }
        auto end = std::chrono::steady_clock::now();
        double ns = std::chrono::duration<double, std::nano>(end - start).count() / n_repeat;
        block_ns.push_back(ns);
    }
    dmp_probabilities(params, L, E, phase2, order, anti != 0, P);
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
    std::printf("method dmp_order_%d\n", order);
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) std::printf("P %d %d %.17g\n", a, b, P[a][b]);
    std::printf("time_ns_median %.12g\n", quantile(0.5));
    std::printf("time_ns_mean %.12g\n", mean);
    std::printf("time_ns_p10 %.12g\n", quantile(0.1));
    std::printf("time_ns_p90 %.12g\n", quantile(0.9));
    std::printf("sink %.17g\n", (double)sink);
    return 0;
}
