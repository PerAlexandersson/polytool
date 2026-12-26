// Verify the polynomial sign test in doc/negative-euler-homotopy.md.
// Build with C++17 and -lgmpxx -lgmp. OpenMP is optional.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = mpz_class;
using Row = std::vector<Integer>;

static void divide(Integer &x, const Integer &y) {
    if (y == 0)
        throw std::runtime_error("vanishing pivot");
    Integer rem;
    mpz_tdiv_qr(x.get_mpz_t(),rem.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    if (rem != 0) throw std::runtime_error("nonexact division");
}

// A_d(x,y) = sum_j gamma[d,j] (xy)^j (x+y)^(d-2j).
static Row gamma_next(const Row &p, const Row &q, int d, int m) {
    Row r(d/2+1);
    for (int j=0; j<=d/2; ++j) {
        if (j<int(p.size())) r[j] = (1+m*j)*p[j];
        if (j>0) r[j] += (2*m*(d+1-2*j))*p[j-1] - (m*j*(d-j))*q[j-1];
        if (j>1) r[j] -= (m*(d+1-2*j)*(d+2-2*j))*q[j-2];
    }
    return r;
}

// Fraction-free elimination on the rows a,b,ta,tb,... of the Hurwitz matrix.
// At m=2 the intermediate positive pivots also prove strict interlacing.
static Integer hurwitz(Row a, Row b, int n) {
    Integer old=1;
    for (int i=1; i<n; ++i) {
        Row u(b.size()-1);
        for (int j=1; j<int(b.size()); ++j) {
            u[j-1] = a[0]*b[j];
            if (j<int(a.size()))
                mpz_submul(u[j-1].get_mpz_t(), b[0].get_mpz_t(), a[j].get_mpz_t());
            divide(u[j-1],old);
        }
        old = b[0];
        b.swap(a); a.swap(u);
        if (a[0]<=0) throw std::runtime_error("nonpositive pivot");
    }
    return a[0];
}

// Upper bound on degree in m. The first column contributes degree 0.
static int bound(int n) { return (n/2)*(n-1) + ((n-1)/2)*(n-2); }

// Values at m = 2,3,...,2+D. Convert from forward differences to
// coefficients in powers of m-2 using nested multiplication.
static bool positive(Row &values) {
    int D=int(values.size())-1;
    Row a(D+1);
    Integer fact=1;
    for (int k=0; k<=D; ++k) {
        if (k) fact *= k;
        a[k] = values[0];
        divide(a[k],fact);
        for (int j=0; j<D-k; ++j) values[j] = values[j+1]-values[j];
    }
    for (int k=D-1; k>=0; --k)
        for (int j=k; j<D; ++j)
            mpz_submul_ui(a[j].get_mpz_t(),a[j+1].get_mpz_t(),k);
    // Check the predicted exact degree D and the second coefficient
    // even after translating back from m = 2+u to m = 1/4+u.
    return a[D] > 0 && 4*a[D-1] > (7*D)*a[D] && a[0] > 0
        && std::all_of(a.begin(),a.end(),[](const Integer &v){return v>=0;});
}

int main(int argc, char **argv) {
    if (argc!=2) return 2;
    int N=std::stoi(argv[1]);
    if (N<2 || N>100) return 2;
    std::vector<Row> det(N+1);
    for (int d=2; d<=N; ++d) {
        det[d].resize(bound(d)+1);
    }
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (int j=0; j<=bound(N); ++j) {
        Row q{1}, p{1};
        for (int d=2; d<=N; ++d) {
            Row r=gamma_next(p,q,d,j+2);
            if (j<=bound(d)) det[d][j]=hurwitz(p,r,d);
            q.swap(p); p.swap(r);
        }
    }
    std::vector<int> ok(N+1);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (int d=N; d>=2; --d)
        ok[d]=positive(det[d]);
    for (int d=2; d<=N; ++d) if (!ok[d]) {
        std::cerr << "certificate failed at degree " << d << '\n';
        return 1;
    }
    std::cout << "Certified degrees 1 through " << N << " for all real m >= 2.\n";
}
