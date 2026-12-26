// Verify the leading Hankel signs in doc/negative-euler-differences.md.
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

// J,G,T in the proof. Only the leading coefficient of J and the
// floor(n/2) prescribed determinants enter the test.
static Row samples(int n, int m) {
    const int d = (n-1)/2, r = n/2;
    Row g(d+2), p(d+2), h, t(d+2), j(d+2);
    g[0] = p[0] = 1;
    for (int i = 2; i <= n+1; ++i) {
        h = Row(d+2);
        for (int k = 0; k <= i/2; ++k) {
            int b = i+1-2*k;
            h[k] = (1+m*k)*p[k];
            if (k) h[k] += (2*m*b)*p[k-1] - (m*k*(i-k))*g[k-1];
            if (k > 1) h[k] -= (m*b*(b+1))*g[k-2];
        }
        if (i <= n) {
            g.swap(p);
            p.swap(h);
        }
    }
    for (int k = 1; k <= d+1; ++k) {
        t[k] = p[k]-g[k];
        j[k-1] = h[k]-2*p[k]+g[k];
    }
    Row result(r+1);
    result[r] = j[d];
    for (int i = 0; i < r; ++i) {
        const int k = i/2+1, e = i%2, size = n-k;
        Matrix rows;
        auto append = [&](const Row &p, int shift) {
            rows.emplace_back(size);
            for (int a = 0; a <= d+1 && a+shift < size; ++a)
                rows.back()[a+shift] = p[a];
        };
        for (int a = 0; a < r; ++a) {
            if (e <= a && a < e+k) append(j, a);
            if (a <= d-k) append(g, a);
            if (a < r-k) append(t, a);
        }
        if (int(rows.size()) != size) throw std::runtime_error("wrong minor size");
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
    if (argc != 2 && argc != 3) return 2;
    const int m = argc == 3 ? std::stoi(argv[2]) : 0;
    if (argc == 3 && (m < 2 || m > 10000)) return 2;
    int limit = std::stoi(argv[1]);
    if (limit < 2 || limit > (m ? 128 : 80)) return 2;
    for (int n = 2; n <= limit; ++n) {
        int r = n/2;
        int degree = m ? 0 : n*(n-1);
        Matrix table(degree+1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic)
        #endif
        for (int u = 0; u <= degree; ++u) table[u] = samples(n, m ? m : 2+u);
        for (int i = 0; i <= r; ++i) {
            Row values;
            for (auto &row : table) values.push_back(std::move(row[i]));
            if (!m) values.resize(1+(i == r ? n : (n-i/2-1)*n));
            if (!positive(std::move(values))) {
                std::cerr << "Failed for n=" << n << ", test " << i << '\n';
                return 1;
            }
        }
        std::cout << "Verified " << r+1 << " signs in row " << n;
        if (m) std::cout << " at m=" << m;
        std::cout << std::endl;
    }
}
