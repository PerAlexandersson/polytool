// Check the simple negative zeros and strict interlacing of consecutive
// negative-lag Eulerian rows. Only the search for test points uses doubles.
// c++ -std=c++17 -O3 check-negative-euler-rows.cpp -lgmpxx -lgmp -o check-rows
// ./check-rows 2 1000
#include <cmath>
#include <gmpxx.h>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
static_assert(std::numeric_limits<unsigned long>::digits >= 64);
using Row = std::vector<mpz_class>;

// The modulus of the argument is u / 2^e with 2^47 <= u < 2^48.
struct Point {
    unsigned long u;
    int e;
};

Point dyadic(double t) {
    double b = -t / std::log(2.);
    if (!(b < 0 && b > -1000000))
        throw std::runtime_error("invalid exponent");
    int e = 47 - static_cast<int>(std::floor(b));
    return {static_cast<unsigned long>(std::exp2(b + e)), e};
}

bool before(Point x, Point y) {
    return x.e > y.e || (x.e == y.e && x.u < y.u);
}

int sign(const Row &p, Point x) {
    // All coefficients are scaled by 2^32. Each division in Horner's
    // rule contributes less than one unit to the absolute error, since
    // the modulus of the argument is at most one.
    mpz_class v = p.back();
    for (int k = static_cast<int>(p.size()) - 2; k >= 0; --k) {
        v *= x.u;
        v >>= x.e;
        mpz_sub(v.get_mpz_t(), p[k].get_mpz_t(), v.get_mpz_t());
    }
    if (v > p.size())
        return 1;
    if (v < -static_cast<long>(p.size()))
        return -1;
    return 0;
}

Row next_row(const Row &p, const Row &prev, int m, int n) {
    Row q(n + 2);
    q[n + 1] = q[0] = p[0];
    for (int j = 1; j <= n; ++j) {
        int i = n + 1 - j;
        q[j] = (1 + m * j) * p[j] + (1 + m * i) * p[j - 1] - m * j * i * prev[j - 1];
    }
    return q;
}

void check(int m, int limit) {
    if (m < 2 || m > 5 || limit < 2 || limit > 10000)
        throw std::runtime_error("expected 2 <= m <= 5, 2 <= degree <= 10000");
    Row prev(1, mpz_class(1) << 32), p(2, prev[0]);
    std::vector<double> pos(limit), step(limit);
    constexpr double speed[] = {0, 0, 3.14, 3.97, 4.26, 4.41};
    for (int n = 1; n < limit; ++n) {
        Row q = next_row(p, prev, m, n);
        Point last{0, 2000000};
        for (int i = 1; i <= n; ++i) {
            // Search near the previous point plus its estimated motion.
            if (i == n)
                step[i] = speed[m] / (i + 0.5);
            double a = pos[i] + (n == i ? 0.5 : 1.0) * step[i];
            bool ok = false;
            for (int k = 0; k <= 50; ++k) {
                double offset = (k % 2 ? 1 : -1) * ((k + 1) / 2) * 0.25;
                double t = a + offset * step[i];
                if (t <= 0)
                    continue;
                Point x = dyadic(t);
                if (x.u < (1UL << 47) || x.u >= (1UL << 48) || x.e < 48 || !before(last, x))
                    continue;
                // From zero toward -1, expect the next row to change
                // sign first and then the current row, alternately.
                if (sign(p, x) != (i / 2 % 2 ? -1 : 1) ||
                    sign(q, x) != ((i + 1) / 2 % 2 ? -1 : 1))
                    continue;
                if (n > i)
                    step[i] = 0.8 * step[i] + 0.2 * (t - pos[i]);
                pos[i] = t;
                last = x;
                ok = true;
                break;
            }
            if (!ok) {
                std::cerr << "no certificate at n=" << n << ", gap=" << i << '\n';
                throw std::runtime_error("inconclusive");
            }
        }
        prev.swap(p);
        p.swap(q);
    }
    std::cout << "m=" << m << " verified through degree " << limit << '\n';
}
} // namespace
int main(int argc, char **argv) {
    if (argc != 3)
        return 2;
    check(std::stoi(argv[1]), std::stoi(argv[2]));
}
