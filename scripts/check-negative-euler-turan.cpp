// Verify shifted Turan inequalities on the full parameter ray.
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

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > 500) return 2;
    Matrix a{{1}}, g{{1}};
    long long total = 0;
    for (int n = 1; n < limit; ++n) {
        Matrix h = next_gamma(n+1, a, g);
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
