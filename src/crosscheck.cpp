// Independent zero-dependency ISO C++17 analytical cross-check for PC-2222 Theorems 1-4.
// Compiled with: g++ -std=c++17 -O2 -Wall -Wextra -Werror
// Reads no Python output except prints JSON values for comparison against data/results_t{1..4}.json.

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double f_cnt(double c) {
    return (2.0 + c) * (1.0 - c) * (1.0 - c) / 4.0;
}

double solve_c_lt(double ci, double tau_tilde) {
    double c = ci;
    for (int it = 0; it < 60; ++it) {
        double s = std::sqrt(1.0 - c * c);
        double g = s * (ci - c) - tau_tilde;
        double dg = (-c * (ci - c) - (1.0 - c * c)) / s;
        double step = g / dg;
        c -= step;
        if (std::abs(step) < 1e-15) break;
    }
    return c;
}

double f_lt_exact(double ci, double tau_tilde) {
    double c = solve_c_lt(ci, tau_tilde);
    return f_cnt(c) + 0.75 * (1.0 - c * c) * (ci - c);
}

double invert_c_from_f(double f_target) {
    double lo = -1.0, hi = 1.0;
    for (int it = 0; it < 120; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f_cnt(mid) > f_target) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// 64-point composite Gauss-Legendre on [a, b] (for independent check of exp-decay strain integral)
double exp_decay_g_quad(double u, double c) {
    // 16-panel midpoint-Gauss6? Even simpler: Simpson with 20000 intervals => <1e-14 accuracy!
    const int n = 20000;
    const double h = (1.0 - c) / n;
    auto integrand = [&](double zt) {
        double A = (1.0 - c * c) - 2.0 * c * zt - zt * zt;
        return A * std::exp(-u * zt);
    };
    double sum = integrand(0.0) + integrand(1.0 - c);
    for (int k = 1; k < n; ++k) {
        sum += ((k % 2 == 1) ? 4.0 : 2.0) * integrand(k * h);
    }
    double num = (h / 3.0) * sum;
    double V = (4.0 / 3.0) * f_cnt(c);
    return num / V;
}

double f_wb_pI_hex6(double c) {
    if (c >= 0.0) return (1.0 - c) * (3.0 - c) / 6.0;
    return 1.0 - (1.0 + c) * (3.0 + c) / 6.0;
}

double f_wb_pII_hex6(double c) {
    if (c >= 0.5) return (2.0 / 3.0) * (1.0 - c) * (1.0 - c);
    if (c >= -0.5) return 0.5 - (2.0 / 3.0) * c;
    return 1.0 - (2.0 / 3.0) * (1.0 + c) * (1.0 + c);
}

double f_wb_12(double c, double rho) {
    if (c < 0.0) return 1.0 - f_wb_12(-c, rho);
    const double s3 = std::sqrt(3.0);
    const double D = 4.0 * rho - s3 * (1.0 + rho * rho);
    const double x2 = s3 * rho - 1.0;
    const double x3 = 2.0 - s3 * rho;
    if (c >= x2) return (1.0 - c) * (4.0 * rho - s3 * (1.0 + c)) / (6.0 * D);
    if (c >= x3) return (1.0 / 3.0) + s3 * (c * c - 4.0 * c + 1.0) / (18.0 * D);
    return 0.5 - rho * c / (3.0 * D);
}

double max_diff_wb_12(double rho) {
    const double s3 = std::sqrt(3.0);
    const double D = 4.0 * rho - s3 * (1.0 + rho * rho);
    const double disc2 = 48.0 - 108.0 * D * (8.0 * s3 - 27.0 * D);
    const double c_star = (4.0 * s3 + std::sqrt(disc2)) / (54.0 * D);
    return std::abs(f_wb_12(c_star, rho) - f_cnt(c_star));
}

double log_sum_exp(double a, double b) {
    double m = std::max(a, b);
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

} // namespace

int main() {
    // T1: WVB R*=5, 90 deg, gamma=0.434, tau=-0.26; fold at 90 deg; 2506.16978 Eq. (5)
    double t_wvb5 = -0.26 / (0.434 * 5.0);
    double f_lt_wvb5 = f_lt_exact(0.0, t_wvb5);
    double c_fold_90 = std::sqrt(0.5);
    double f_fold_90 = f_cnt(c_fold_90) - 0.75 * (1.0 - c_fold_90 * c_fold_90) * c_fold_90;
    double th125 = 125.0 * kPi / 180.0;
    double p2_30 = 30.0 * kPi / 180.0;
    double gstar_125 = -std::cos(th125) * (std::cos(th125 + p2_30) - std::cos(th125)) / std::sin(p2_30);

    // T2: Wulff-Winterbottom exact max differences (12-sided TIP4P/Ice + 6-sided limits) and Wulff/iso ratio
    double max_basal = 1.0 / (6.0 * std::sqrt(3.0));
    double c_pI_hex6 = (2.0 + std::sqrt(13.0)) / 9.0;
    double max_pI_hex6 = std::abs(f_wb_pI_hex6(c_pI_hex6) - f_cnt(c_pI_hex6));
    double max_pII_hex6 = std::abs(f_wb_pII_hex6(1.0 / 3.0) - f_cnt(1.0 / 3.0));
    double rho_pI = 30.7 / 31.6;
    double rho_pII = 31.6 / 30.7;
    double max_pI_12 = max_diff_wb_12(rho_pI);
    double max_pII_12 = max_diff_wb_12(rho_pII);
    double A12 = 6.0 * (4.0 * 31.6 * 30.7 - std::sqrt(3.0) * (31.6 * 31.6 + 30.7 * 30.7));
    double wulff_iso = (2.0 * 27.2 * A12) / ((4.0 * kPi / 3.0) * 29.8 * 29.8 * 29.8);
    double fp1_15 = f_wb_12(15.0 / 31.6, rho_pI);
    double fp2_15 = f_wb_12(15.0 / 30.7, rho_pII);
    double eta_sw_pII = ((1.0 - 2.0 * fp2_15) * 27.2) / 15.0;
    double eta_sw_pI = ((1.0 - 2.0 * fp1_15) * 27.2) / 15.0;

    // T3: LT patch b^2_crit and rare active-site crossover
    auto b2_crit = [](double tau_t) {
        double f0 = f_lt_exact(0.0, tau_t);
        double f1 = f_lt_exact(0.8, tau_t);
        return (4.0 / 3.0) / 0.8 * (f0 - f1);
    };
    double phi = 1e-4, B = 40.0;
    double f0 = f_cnt(0.0), fs = f_cnt(0.8);
    double c_cb = (1.0 - phi) * 0.0 + phi * 0.8;
    double ln_Rtot = log_sum_exp(std::log(1.0 - phi) - B * f0, std::log(phi) - B * fs);
    double log10_R = (ln_Rtot - (-B * f_cnt(c_cb))) / std::log(10.0);
    double B_cross = std::log((1.0 - phi) / phi) / (f0 - fs);

    // T4: Uniform & exponential strain + J-CNT inversion circularity (TIP4P/Ice d=4)
    double c40 = std::cos(40.0 * kPi / 180.0);
    double f_s40 = f_cnt(c40) / (0.8 * 0.8);
    double th_app40 = std::acos(invert_c_from_f(f_s40)) * 180.0 / kPi;
    double g_att_u2 = exp_decay_g_quad(2.0, c40);
    double c_inv_d4 = invert_c_from_f(11.4 / 457.0);
    double th_inv_d4 = std::acos(c_inv_d4) * 180.0 / kPi;
    double sin_d4 = std::sqrt(1.0 - c_inv_d4 * c_inv_d4);
    double dth_dlnA = (4.0 / (3.0 * 457.0 * sin_d4 * sin_d4 * sin_d4)) * 180.0 / kPi;

    std::cout << std::setprecision(17)
              << "{\n"
              << "  \"T1\": {\"f_LT_wvb5\": " << f_lt_wvb5 << ", \"f_fold_90\": " << f_fold_90 << ", \"gstar_2506_125\": " << gstar_125 << "},\n"
              << "  \"T2\": {\"max_basal\": " << max_basal << ", \"max_pI_12\": " << max_pI_12 << ", \"max_pII_12\": " << max_pII_12
              << ", \"max_pI_hex6\": " << max_pI_hex6 << ", \"max_pII_hex6\": " << max_pII_hex6
              << ", \"wulff_iso\": " << wulff_iso << ", \"eta_sw_pII\": " << eta_sw_pII << ", \"eta_sw_pI\": " << eta_sw_pI << "},\n"
              << "  \"T3\": {\"b2_0\": " << b2_crit(0.0) << ", \"b2_m0p02\": " << b2_crit(-0.02) << ", \"b2_p0p02\": " << b2_crit(0.02)
              << ", \"log10_R\": " << log10_R << ", \"B_cross\": " << B_cross << "},\n"
              << "  \"T4\": {\"f_s40\": " << f_s40 << ", \"th_app40\": " << th_app40 << ", \"g_att_u2\": " << g_att_u2
              << ", \"th_inv_d4\": " << th_inv_d4 << ", \"dth_dlnA\": " << dth_dlnA << "}\n"
              << "}\n";
    return 0;
}
