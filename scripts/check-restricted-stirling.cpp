// Verify the first nonreal pair for maximum block size 5 and check
// maximum block size 6 through n=720. See doc/restricted-stirling.md.
// c++ -std=c++17 -O3 scripts/check-restricted-stirling.cpp -lgmpxx -lgmp -o /tmp/check-stirling
// /tmp/check-stirling

#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
constexpr int max_n = 720;
constexpr int max_m = 6;
static_assert(std::numeric_limits<unsigned long>::digits >= 64,
              "The table of binomial coefficients requires a 64-bit unsigned long");

// All entries and intermediate products are bounded by 720^5.
using Choices = std::array<std::array<unsigned long, max_m>, max_n + 1>;

Choices choices() {
    Choices c{};
    for (int n = 1; n <= max_n; ++n) {
        c[n][0] = 1;
        for (int j = 1; j < std::min(n, max_m); ++j)
            c[n][j] = c[n][j - 1] * (n - j) / j;
    }
    return c;
}

void check_laguerre(const Choices &c) {
    constexpr int m = 5, n = 718, x = -1855;
    std::array<mpz_class, m> p{}, d{}, e{};
    p[0] = 1;
    for (int i = 1; i <= n; ++i) {
        mpz_class a = 0, b = 0, h = 0;
        for (int j = 0; j < std::min(i, m); ++j) {
            const int k = (i - 1 - j) % m;
            a += c[i][j] * p[k];
            b += c[i][j] * d[k];
            h += c[i][j] * e[k];
        }
        p[i % m] = x * a;
        d[i % m] = a + x * b;
        e[i % m] = 2 * b + x * h;
    }
    const mpz_class product = p[n % m] * e[n % m];
    const mpz_class square = d[n % m] * d[n % m];
    if (!(637 * product < 1000 * square && 1000 * square < 638 * product))
        throw std::runtime_error("Laguerre witness failed");
    std::cout << "m=5, n=718, x=-1855. 637 p p'' < 1000 (p')^2 < 638 p p''\n";
}

void check_signs(const Choices &c, int m, int limit) {
    std::vector<int> last(limit + 1), changes(limit + 1);
    // Evaluate all rows at -u/2^e with exact integers p[n] scaled
    // by 2^(e*n). Use a ring buffer and Horner evaluation in 2^e.
    auto sample = [&](const mpz_class &u, unsigned int e) {
        std::array<mpz_class, max_m + 1> p{};
        p[0] = 1;
        for (int n = 1; n <= limit; ++n) {
            auto &w = p[n % (m + 1)];
            int j = std::min(n, m) - 1;
            w = c[n][j] * p[(n - 1 - j) % (m + 1)];
            for (--j; j >= 0; --j) {
                w <<= e;
                mpz_addmul_ui(w.get_mpz_t(), p[(n - 1 - j) % (m + 1)].get_mpz_t(), c[n][j]);
            }
            w *= -u;
            const int s = sgn(w);
            if (s * last[n] < 0)
                ++changes[n];
            if (s)
                last[n] = s;
        }
    };
    mpz_class u;
    if (m == 5) {
        for (unsigned long k = 1; k <= 4506; ++k) {
            mpz_ui_pow_ui(u.get_mpz_t(), k, 5);
            sample(u, 50);
        }
        for (int j = 6600; j <= 9000; ++j)
            sample(j, 2);
    } else {
        for (unsigned long k = 1; k <= 5980; ++k) {
            mpz_ui_pow_ui(u.get_mpz_t(), k, 6);
            sample(u, 64);
        }
    }
    for (int n = 1; n <= limit; ++n) {
        const int expected = n - (n + m - 1) / m - ((m == 5 && n == 718) ? 2 : 0);
        if (changes[n] != expected) {
            std::cerr << "m=" << m << ", n=" << n << ", changes=" << changes[n] << '\n';
            throw std::runtime_error("unexpected sign count");
        }
    }
    std::cout << "m=" << m << ". All sign counts verified through n=" << limit
              << ", final row has " << changes[limit] << " changes\n";
}
} // namespace

int main() {
    const auto c = choices();
    check_laguerre(c);
    check_signs(c, 5, 718);
    check_signs(c, 6, 720);
}
