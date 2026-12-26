// Verify the two by two blocks in the polynomial identity for Eulerian rows.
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
    if (y == 0) throw std::runtime_error("vanishing pivot");
    Integer rem;
    mpz_tdiv_qr(x.get_mpz_t(),rem.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    if (rem != 0) throw std::runtime_error("nonexact division");
}

static Row gamma_next(const Row &p, const Row &q, int d, int m) {
    Row r(d/2+1);
    for (int j=0; j<=d/2; ++j) {
        if (j<int(p.size())) r[j] = (1+m*j)*p[j];
        if (j>0) r[j] += (2*m*(d+1-2*j))*p[j-1] - (m*j*(d-j))*q[j-1];
        if (j>1) r[j] -= (m*(d+1-2*j)*(d+2-2*j))*q[j-2];
    }
    return r;
}

// Solve A X+B Y=C with columns A,B,tA,tB,... . Return
// det times the coefficients of X,Y in column order and then det.
// The pivots are (3) of doc/negative-euler-homotopy.md, shifted by one.
// Check the returned vector by direct multiplication below.
static Row solve(Row a, Row b, Row c) {
    const int d=int(c.size());
    Row alpha(d),beta(d),gamma(d);
    Integer prev=1;
    for (int i=0; i<d; ++i) {
        if (a[0]<=0) throw std::runtime_error("nonpositive pivot");
        alpha[i]=a[0]; beta[i]=i>=2 ? alpha[i-2] : Integer(1); gamma[i]=c[0];
        if (i==d-1) break;
        // Fraction-free Euclidean step. Shift the constant term out.
        for (Row *v : {&b,&c}) {
            v->resize(std::max(a.size(),v->size()));
            for (int j=1; j<int(v->size()); ++j) {
                (*v)[j]*=alpha[i];
                if (j<int(a.size())) mpz_submul((*v)[j].get_mpz_t(),(*v)[0].get_mpz_t(),a[j].get_mpz_t());
                divide((*v)[j],v==&b ? beta[i] : prev);
            }
            v->erase(v->begin());
        }
        prev=alpha[i];
        a.swap(b);
    }
    Row y(d+1);
    y[d]=alpha.back();
    // Reverse the Euclidean steps with determinant scaling.
    for (int i=d-1; i>=0; --i) {
        for (int j=i; j<d; j+=2) {
            if (j==i) y[j]=gamma[i]*y[d];
            y[j]*=beta[i];
            if (j+1<d) {
                Integer temp=y[j+1];
                if (i) {temp*=alpha[i-1];}
                y[j]-=temp;
            }
            divide(y[j],alpha[i]);
        }
    }
    return y;
}

static Row tests(const Row &g, const Row &p, const Row &h) {
    int d=int(g.size())-1, s=2*d+1;
    Row a(s);
    // Last column is [G(-t)H(t)-2P(t)+G(t)]/t.
    for (int i=0; i<=d; ++i)
        for (int j=0; j<int(h.size()); ++j)
            if (i+j) a[i+j-1]+=(i%2?-1:1)*g[i]*h[j];
    for (int i=1; i<int(p.size()); ++i) a[i-1]-=2*p[i];
    for (int i=1; i<=d; ++i) a[i-1]+=g[i];
    Row y=solve(g,p,a);
    // Verify the identity by multiplication of columns.
    for (int i=0; i<s; ++i) a[i]*=y[s];
    for (int i=0; i<s; ++i) {
        const auto &r=(i%2==0?g:p);
        for (int j=0; j<int(r.size()); ++j)
            mpz_submul(a[i/2+j].get_mpz_t(),r[j].get_mpz_t(),y[i].get_mpz_t());
    }
    for (const auto &v : a) if (v!=0) throw std::runtime_error("identity failed");
    // R, R M_{d+1}, then G_j, 2R(L_j-G_j), 4R^2(G_j M_j-L_j^2).
    Row r{y[s],(d%2?-1:1)*y[2*d]};
    for (int j=1; j<=d; ++j) {
        Integer m=(j%2?1:-1)*y[2*j-2], l=(j%2?-1:1)*y[2*j-1];
        r.push_back(g[j]);
        r.push_back(l-2*g[j]*y[s]);
        r.push_back(4*g[j]*m*y[s]-l*l);
    }
    return r;
}

// Recover the power coefficients from forward differences at zero.
static bool positive(Row &values) {
    int d=int(values.size())-1;
    Row a(d+1);
    Integer fact=1;
    for (int k=0; k<=d; ++k) {
        if (k) fact*=k;
        a[k]=values[0];
        divide(a[k],fact);
        for (int j=0; j<d-k; ++j) values[j]=values[j+1]-values[j];
    }
    for (int k=d-1; k>=0; --k)
        for (int j=k; j<d; ++j)
            mpz_submul_ui(a[j].get_mpz_t(),a[j+1].get_mpz_t(),k);
    return a[0]>0 && std::all_of(a.begin(),a.end(),[](auto &v){return v>=0;});
}

static void check(int n, int m) {
    int d=(n-1)/2;
    int bound=(d+1)*(n-2)+d*(n-1);
    int deg=2*bound+2*n-2;
    Matrix b(3*d+2);
    for (int i=0; i<int(b.size()); ++i)
        b[i].resize(m?1:1+(i==0?bound:i==1?bound+n:i%3==2?n-2:i%3==0?bound+n-1:deg));
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (int j=0; j<=(m?0:deg); ++j) {
        int param=m?m:2+j;
        Row q{1},p{1};
        for (int k=2; k<=n; ++k) {
            Row h=gamma_next(p,q,k,param);
            q.swap(p);p.swap(h);
        }
        Row v=tests(q,p,gamma_next(p,q,n+1,param));
        for (int i=0; i<int(b.size()); ++i)
            if (j<int(b[i].size())) b[i][j]=v[i];
    }
    std::vector<int> ok(b.size());
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (int i=0; i<int(b.size()); ++i) ok[i]=positive(b[i]);
    for (int i=0; i<int(b.size()); ++i) if (!ok[i]) {
        std::cerr << "failure at n="<<n<<", test="<<i<<'\n';
        throw std::runtime_error("inconclusive");
    }
}
int main(int argc, char **argv) {
    if (argc<2 || argc>3) return 2;
    int n=std::stoi(argv[1]),m=argc==3?std::stoi(argv[2]):0;
    if (n<2 || (argc==2 && n>100) || (argc==3 && (n>300 || m<2 || m>1000))) return 2;
    for (int k=2; k<=n; ++k) {
        check(k,m);
        std::cout << "verified n="<<k<<std::endl;
    }
}
