// Verify the leading Hankel signs in doc/negative-euler-triples.md.
// Build with C++17 and -lgmpxx -lgmp. OpenMP is optional.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = mpz_class;
using Row = std::vector<Integer>;
using Matrix = std::vector<Row>;

static void divide(Integer &x, const Integer &y) {
    if (y == 0 || !mpz_divisible_p(x.get_mpz_t(), y.get_mpz_t()))
        throw std::runtime_error("nonexact division");
    mpz_divexact(x.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
}

static Integer determinant(Matrix a) {
    const int size = int(a.size());
    Integer prev = 1;
    int sign = 1;
    for (int k = 0; k < size-1; ++k) {
        if (a[k][k] == 0) {
            int i = k+1;
            while (i < size && a[i][k] == 0) ++i;
            if (i == size) return 0;
            a[k].swap(a[i]);
            sign = -sign;
        }
        for (int i = k+1; i < size; ++i) {
            for (int j = k+1; j < size; ++j) {
                if (a[i][j] == 0 && (a[k][j] == 0 || a[i][k] == 0)) continue;
                a[i][j] *= a[k][k];
                mpz_submul(a[i][j].get_mpz_t(), a[i][k].get_mpz_t(), a[k][j].get_mpz_t());
                divide(a[i][j], prev);
            }
        }
        prev = a[k][k];
    }
    return sign*a.back().back();
}

static Row samples(int n, int m) {
    int d = n/2;
    Row a(d+1), g(d+1), f(d+1), t(d+1);
    a[0] = g[0] = 1;
    for (int i = 2; i <= n; ++i) {
        Row b(d+1);
        for (int j = 0; j <= i/2; ++j) {
            int p = i+1-2*j;
            b[j] = (1+m*j)*g[j];
            if (j) b[j] += (2*m*p)*g[j-1] - (m*j*(i-j))*a[j-1];
            if (j > 1) b[j] -= (m*p*(p+1))*a[j-2];
        }
        a.swap(g);
        g.swap(b);
    }
    for (int j = 0; j <= d; ++j) {
        t[j] = j*g[j];
        if (n%2) f[j] = g[d]*a[j] - (n-2*j)*a[d]*g[j];
        else f[j] = a[j];
    }
    if (f[d] != 0) throw std::runtime_error("wrong degree of F");
    Row result(d);
    for (int i = 0; i < d; ++i) {
        int k = i/2+1, e = i%2;
        Matrix rows;
        auto append = [&](const Row &p, int shift) {
            rows.emplace_back(2*d-1);
            for (int j = 0; j <= d && j+shift < 2*d-1; ++j)
                rows.back()[j+shift] = p[j];
        };
        // Remove the final G shift and the last column of the 2d-minor.
        for (int r = 0; r < d; ++r) {
            if (e <= r && r < e+k) append(f, r);
            if (r < d-1) append(g, r);
            if (r < d-k) append(t, r);
        }
        if (int(rows.size()) != 2*d-1) throw std::runtime_error("wrong minor size");
        result[i] = determinant(std::move(rows));
    }
    return result;
}

static bool positive(Row values) {
    const int degree = int(values.size())-1;
    Row a(degree+1);
    Integer fact = 1;
    for (int k = 0; k <= degree; ++k) {
        if (k) fact *= k;
        a[k] = values[0];
        divide(a[k], fact);
        for (int j = 0; j < degree-k; ++j) values[j] = values[j+1]-values[j];
    }
    for (int k = degree-1; k >= 0; --k)
        for (int j = k; j < degree; ++j)
            mpz_submul_ui(a[j].get_mpz_t(), a[j+1].get_mpz_t(), k);
    return a[0] > 0 && std::all_of(a.begin(), a.end(), [](const Integer &x){return x >= 0;});
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > 80) return 2;
    for (int n = 2; n <= limit; ++n) {
        int d = n/2;
        int degree = (2*d-1)*(n-1) + (n%2 ? (d+1)/2*(n-2) : 0);
        Matrix table(degree+1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
        #endif
        for (int u = 0; u <= degree; ++u) table[u] = samples(n, 2+u);
        for (int i = 0; i < d; ++i) {
            Row values;
            for (auto &row : table) values.push_back(std::move(row[i]));
            if (!positive(std::move(values))) {
                std::cerr << "Failed for n=" << n << ", k=" << i/2+1 << ", e=" << i%2 << '\n';
                return 1;
            }
        }
        std::cout << "Verified " << d << " polynomials in row " << n << std::endl;
    }
}
