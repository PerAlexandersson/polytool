// Verify shifted Turan inequalities or the two Wronskians on the full parameter ray.
// Run with a degree limit, optionally followed by --wronskians or --bezout.
// Build with C++17 and -lgmpxx -lgmp. OpenMP is optional.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using Integer = mpz_class;
using Row = std::vector<Integer>;
using Matrix = std::vector<Row>;

// Each row is a coefficient of u=m-2 in Gamma_n(t).
static Matrix next_gamma(int n, const Matrix &a, const Matrix &g) {
    Matrix h(n, Row(n/2+1));
    for (int i = 0; i < int(g.size()); ++i) {
        for (int j = 0; j <= n/2; ++j) {
            int p = n+1-2*j;
            Integer w = 0;
            if (j < int(g[i].size())) {
                h[i][j] += g[i][j];
                w += j*g[i][j];
            }
            if (j) w += 2*p*g[i][j-1];
            if (j && i < int(a.size())) {
                w -= j*(n-j)*a[i][j-1];
                if (j > 1) w -= p*(p+1)*a[i][j-2];
            }
            h[i][j] += 2*w;
            h[i+1][j] += w;
        }
    }
    return h;
}

static void product(Row &r, const Matrix &f, const Matrix &g, int power, bool subtract) {
    int start = std::max(0, power+1-int(g.size()));
    for (int i = start; i <= power && i < int(f.size()); ++i) {
        const auto &a = f[i], &b = g[power-i];
        for (int j = 0; j < int(a.size()); ++j) {
            if (a[j] == 0) continue;
            for (int k = 0; k < int(b.size()); ++k) {
                if (b[k] == 0) continue;
                if (subtract) mpz_submul(r[j+k].get_mpz_t(), a[j].get_mpz_t(), b[k].get_mpz_t());
                else mpz_addmul(r[j+k].get_mpz_t(), a[j].get_mpz_t(), b[k].get_mpz_t());
            }
        }
    }
}

// Add the selected u coefficient of W(f,g) = f'g-fg'.
static void wronskian(Row &r, const Matrix &f, const Matrix &g, int power) {
    int start = std::max(0, power+1-int(g.size()));
    for (int i = start; i <= power && i < int(f.size()); ++i) {
        const auto &a = f[i], &b = g[power-i];
        for (int j = 0; j < int(a.size()); ++j) {
            if (a[j] == 0) continue;
            for (int k = 0; k < int(b.size()); ++k) {
                if (b[k] == 0 || j == k) continue;
                r[j+k-1] += (j-k)*a[j]*b[k];
            }
        }
    }
}

// Scales to convert powers to Bernstein coefficients after s=v/(1-v).
static Row scales(int n) {
    Row c(n+1);
    Integer common = 1;
    for (int i = 0; i <= n; ++i) {
        mpz_bin_uiui(c[i].get_mpz_t(), n, i);
        mpz_lcm(common.get_mpz_t(), common.get_mpz_t(), c[i].get_mpz_t());
    }
    for (auto &x : c) x = common/x;
    return c;
}

// A negative return value means the proof failed.
static int certify(Row b) {
    const int n = int(b.size())-1;
    std::vector<Row> stack;
    stack.push_back(std::move(b));
    int splits = 0;
    while (!stack.empty()) {
        b = std::move(stack.back());
        stack.pop_back();
        if (b.front() < 0 || b.back() < 0) return -1;
        if (std::all_of(b.begin(), b.end(), [](const Integer &x){return x >= 0;})) continue;
        if (++splits > 20000) return -1;
        Row left(n+1), right(n+1);
        for (int k = n; k >= 0; --k) {
            left[n-k] = b[0] << k;
            right[k] = b[k] << k;
            for (int j = 0; j < k; ++j) b[j] += b[j+1];
        }
        if (left[n] <= 0) return -1;
        stack.push_back(std::move(left));
        stack.push_back(std::move(right));
    }
    return splits;
}

// Fraction-free elimination on the upper triangle tests positive definiteness.
static bool positive_definite(Matrix &a) {
    const int d = int(a.size());
    Integer prev = 1;
    for (int k = 0; k < d; ++k) {
        if (a[k][k] <= 0) return false;
        for (int i = k+1; i < d; ++i) {
            for (int j = i; j < d; ++j) {
                a[i][j] *= a[k][k];
                mpz_submul(a[i][j].get_mpz_t(), a[k][i].get_mpz_t(), a[k][j].get_mpz_t());
                if (!mpz_divisible_p(a[i][j].get_mpz_t(), prev.get_mpz_t())) return false;
                mpz_divexact(a[i][j].get_mpz_t(), a[i][j].get_mpz_t(), prev.get_mpz_t());
            }
        }
        prev = a[k][k];
    }
    return true;
}

// Form [u^power](f(x)g(y)-g(x)f(y))/(x-y) coefficient by coefficient.
static bool bezout(const Matrix &f, const Matrix &g, int d, int power) {
    Matrix b(d, Row(d));
    int start = std::max(0, power+1-int(g.size()));
    for (int i = start; i <= power && i < int(f.size()); ++i) {
        const auto &a = f[i], &c = g[power-i];
        for (int j = 0; j < d; ++j) {
            for (int k = j; k < d; ++k) {
                mpz_addmul(b[j][k].get_mpz_t(), a[k+1].get_mpz_t(), c[j].get_mpz_t());
                mpz_submul(b[j][k].get_mpz_t(), c[k+1].get_mpz_t(), a[j].get_mpz_t());
            }
        }
    }
    for (int i = 1; i < d; ++i)
        for (int k = i; k < d-1; ++k)
            b[i][k] += b[i-1][k+1];
    return positive_definite(b);
}

// a, g, h are the successive gamma rows of indices n-1, n, n+1.
static long long check_wronskians(int n, const Matrix &a, const Matrix &g, const Matrix &h, bool matrices) {
    const int d = (n-1)/2;
    Matrix f(n, Row(d+1)), j(n+1, Row(d+1));
    for (int i = 0; i <= n; ++i) {
        for (int k = 0; k <= d; ++k) {
            j[i][k] = h[i][k+1];
            if (i < n && k+1 <= n/2) {
                f[i][k] = g[i][k+1];
                j[i][k] -= 2*g[i][k+1];
            }
            if (i < n-1 && k < d) {
                f[i][k] -= a[i][k+1];
                j[i][k] += a[i][k+1];
            }
        }
        if (j[i][d] < 0 || (i == 0 && j[i][d] == 0)) return -1;
    }
    const int degree = 2*d-2;
    const Row scale = scales(degree);
    long long total = 0;
    for (int which = 0; which < 2; ++which) {
        // The two matrix degrees are 2*n-2 and 2*n-1.
        const int last = 2*n-2+which;
        std::vector<int> counts(last+1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
        #endif
        for (int power = 0; power <= last; ++power) {
            if (matrices) {
                bool ok = which == 0 ? bezout(a, j, d, power) : bezout(j, f, d, power);
                counts[power] = ok ? 0 : -1;
                continue;
            }
            Row b(degree+1);
            if (which == 0) wronskian(b, a, j, power);
            else wronskian(b, j, f, power);
            // Nonnegative coefficients give the nonnegative t half-axis.
            if (b[0] == 0 && power == 0) {
                counts[power] = -1;
                continue;
            }
            if (std::any_of(b.begin(), b.end(), [](const Integer &x){return x < 0;})) {
                counts[power] = -1;
                continue;
            }
            for (int i = 0; i <= degree; ++i) {
                b[i] *= scale[i];
                if (i%2) b[i] = -b[i];
            }
            counts[power] = certify(std::move(b));
        }
        for (int i = 0; i <= last; ++i) {
            if (counts[i] < 0) {
                std::cerr << "Failed at n=" << n << ", power=" << i
                          << (which == 0 ? ", W(G,J)" : ", W(J,F)") << '\n';
                return -1;
            }
            total += counts[i];
        }
    }
    return total;
}

int main(int argc, char **argv) {
    const bool wronskians = argc == 3 && std::string(argv[2]) == "--wronskians";
    const bool matrices = argc == 3 && std::string(argv[2]) == "--bezout";
    if (argc != 2 && !wronskians && !matrices) return 2;
    const int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > 500) return 2;
    Matrix a{{1}}, g{{1}};
    long long total = 0;
    for (int n = 1; n < limit; ++n) {
        Matrix h = next_gamma(n+1, a, g);
        if (wronskians || matrices) {
            if (n >= 3) {
                const auto count = check_wronskians(n, a, g, h, matrices);
                if (count < 0) return 1;
                total += count;
                if (matrices) std::cout << "Bezout matrices through n=" << n << std::endl;
                else std::cout << "Wronskians through n=" << n << ", "
                               << total << " splits" << std::endl;
            }
            a.swap(g);
            g.swap(h);
            continue;
        }
        const Row scale = scales(n);
        const int degree = std::max(2*n-2, n);
        std::vector<int> counts(degree+1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
        #endif
        for (int power = 0; power <= degree; ++power) {
            Row b(n+1);
            product(b, g, g, power, false);
            product(b, a, h, power, true);
            for (int i = 0; i <= n; ++i) {
                b[i] *= scale[i];
                if (i%2) b[i] = -b[i];
            }
            // Strict positivity of the constant-in-u term, including x=-1.
            counts[power] = power == 0 && b[n] <= 0 ? -1 : certify(std::move(b));
        }
        for (int i = 0; i <= degree; ++i) {
            if (counts[i] < 0) {
                std::cerr << "Failed at n=" << n << ", power=" << i << '\n';
                return 1;
            }
            total += counts[i];
        }
        std::cout << "Through degree " << n+1 << ", " << total << " splits" << std::endl;
        a.swap(g);
        g.swap(h);
    }
}
