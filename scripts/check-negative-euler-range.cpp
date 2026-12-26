// Interval verification of the seam estimate for 2 <= m <= 3.
// Input from check-negative-euler-range.py. See negative-euler-range.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>

using namespace std;
using Z = int64_t;
using W = __int128_t;
constexpr Z U = Z(1) << 43;
struct Bad {};
Z floorq(W a, Z b) {
    if (b <= 0)
        throw Bad{};
    W q = a >= 0 ? a / b : -1 - ((-1 - a) / b);
    if (q < -W(10000) * U || q > W(10000) * U)
        throw Bad{};
    return Z(q);
}
// All inputs are < 10^4 U^2. The largest possible product of
// two scaled endpoints (10^4 U)^2 fits a signed 128-bit integer.
Z isqrt(W a) {
    if (a < 0 || a > W(10000) * U * U)
        throw Bad{};
    Z b = 0;
    for (Z bit = 64 * U; bit; bit /= 2)
        if (W(b + bit) * (b + bit) <= a)
            b += bit;
    return b;
}
struct I {
    Z l, h;
    I() : l(0), h(0) {}
    I(int n) : l(n * U), h(n * U) {}
    I(Z l, Z h) : l(l), h(h) {
        if (l > h || l < -10000 * U || h > 10000 * U)
            throw Bad{};
    }
    bool pos() const { return l > 0; }
    bool neg() const { return h < 0; }
};
I Q(Z n, Z d = 1000) {
    return {floorq(W(n) * U, d), -floorq(-W(n) * U, d)};
}
I hull(I a, I b) {
    return {min(a.l, b.l), max(a.h, b.h)};
}
I ray(I a) {
    return {-a.h, a.h};
}
I operator+(I a, I b) {
    return {a.l + b.l, a.h + b.h};
}
I operator-(I a) {
    return {-a.h, -a.l};
}
I operator-(I a, I b) {
    return a + -b;
}
I operator*(I a, I b) {
    W e = W(a.l) * b.l, f = W(a.l) * b.h, g = W(a.h) * b.l, h = W(a.h) * b.h;
    return {floorq(min(min(e, f), min(g, h)), U), -floorq(-max(max(e, f), max(g, h)), U)};
}
I inv(I a) {
    if (!a.pos())
        throw Bad{};
    return {floorq(W(U) * U, a.h), -floorq(-W(U) * U, a.l)};
}
I operator/(I a, I b) {
    return a * inv(b);
}
I sq(I a) {
    if (a.pos() || a.neg())
        return a * a;
    return {0, (a * a).h};
}
I rt(I a) {
    if (a.l < 0)
        throw Bad{};
    return {isqrt(W(a.l) * U), isqrt(W(a.h) * U) + 1};
}

// Initial barriers scaled by 10^11, indexed by 48000(1/2 - 1/m).
struct Entry { Z l, h; };
Entry table[8001];
I E;  // Full interval for 1/m on the current parameter slice.
struct Edge {I a,b,s,t;};
using Pair = pair<I,I>;
Pair root(I a,I z,I e) {
    I f=1-e-sq(a)+sq(z),g=a*z,c=rt(Q(1,2)*(f+rt(sq(f)+4*sq(g))));
    return {c,g/c};
}
Edge advance(Edge y,I d,I e,Edge &box) {
    auto [a,b,s,t]=y;
    auto [c,f]=root(a,b+s,e);
    I segment=hull(0,d),d2=Q(1,2)*sq(d);
    I S=s+segment*t+hull(0,d2)*20,T=t+segment*s+hull(0,d2)*20;
    I A=a+ray(d),B=b+ray(d);
    auto [C,F]=root(A,B+S,e);
    if (!(F-1).neg() || !(F+1).pos() || !(T-C-1).neg() ||
        !(T-C+1).pos() || !(T-20).neg())
        throw Bad{};
    I den=sq(C)+sq(F);

    // C-iF=sqrt(1-e-(A+iZ)^2), A'=-F,Z'=2T-C.
    // C'+(-i)F'= (AF+Z(2T-C)+i(ZF-A(2T-C)))/(C-iF).
    // F'=((A(2T-C)-ZF)C-(AF+Z(2T-C))F)/den
    I k=A*(2*T-C)-F*(B+S),j=(B+S)*(2*T-C)+F*A;
    I a2=-(C*k-F*j)/den, b2=S-(C*j+F*k)/den;
    box={a-segment*f+hull(0,d2)*a2,b+segment*(t-c)+hull(0,d2)*b2,S,T};
    I d3=Q(1,3)*d2*d;
    return {a-d*f+d2*a2,b+d*(t-c)+d2*b2,s+d*t+d2*s+d3*T,t+d*s+d2*t+d3*S};
}
// Check the Bernstein coefficients of the negative derivative of the Schur slack.
bool schur(I p,I v,I k,I t,I s) {
    I p2=sq(p),k2=sq(k),V=sq(v),a=t*p,b=(s-a)*(1+k*(1-p2)),c=k*(s+a),d=t*(1-k*(1+p2))+2*k*s*p,e=t*k;
    auto pair=[&](I y,I dV){
        I r=1-k2*(sq(1-p2)+2*(1+p2)*y+sq(y)),l=2*k2*(1+p2+y),u=d-e*y;
        I f=2*l*r+4*k/E*(2*(b+c*y)*c+sq(u)-2*e*y*u);
        I g=4*k2*r-2*sq(l)+4*k/E*(2*sq(c)-4*e*u+2*sq(e)*y);
        return r.pos() && f.pos() && (3*f+dV*g).pos();
    };
    return pair(V,-V)&&pair(0,V);
}
int nloc = 0;
int idx;
// z=h/v. Evaluate the discriminant from the known root at z=1.
bool verify(I z,I x,I a,I b,I t,I v,I y,I u2,int depth){
    I R=E*a/u2-t*v,H=-E*b/u2-y,h=v*z;
    I f=sq(R)-sq(H)-(sq(t)-E)*sq(v)*(1-sq(z)),g=2*z*R*H;
    I size=rt(sq(f)+sq(g)),M,N;
    if(f.neg()) {N=rt(Q(1,2)*(size-f));M=g/(2*N);}
    else if(f.pos()) {M=rt(Q(1,2)*(size+f));N=g/(2*M);}
    else {
        I u=Q(1,2)*(size+f),v=Q(1,2)*(size-f);
        M=rt(I(max(Z(0),u.l),u.h));N=rt(I(max(Z(0),v.l),v.h));
        if(g.h<=0)N=-N;else if(g.l<0)N=ray(N);
    }
    for(int i:{-1,1}){
        I l=t*h+i*M,j=y+i*N,den=(sq(l)+sq(j))*u2;
        if((den-sq(E)).neg())continue;
        den=I(max(sq(E).l,den.l),den.h);
        I re=E*(l*a-j*b)/den,im=-E*(l*b+j*a)/den;
        if(idx>=900) return false;

        I delta=(idx>=600?Q(240):idx>=400?Q(130):idx>=200?Q(55):idx>=100?Q(20):I(0));
        if (!(x+Q(15,100)*(delta)-Q(120)).neg() ||
            !(100*sq(E)-(81+36*delta)*den).pos() ||
            !(re-Q(830)-Q(4,10)*delta).pos() ||
            !(im+Q(550)-delta).pos() ||
            !(im+2*x-Q(340)+Q(1,2)*delta).neg()) {
            if(depth>20)return false;
            Z mid=(z.l+z.h)/2;
            return verify(I(z.l,mid),x,a,b,t,v,y,u2,depth+1)&&verify(I(mid,z.h),x,a,b,t,v,y,u2,depth+1);
        }
    }
    ++nloc;return true;
}
// Prove the spectral inequality or localize all remaining eigenvalues
// in the boxes handled by the characteristic check below.
bool locate(I x, Edge state, I spread) {
    auto [a,b,s,t]=state;
    // The edge flow contracts in u at rate at least tanh(x).
    I pad=ray(spread/t);a=a+pad;b=b+pad;
    auto [c,d]=root(a,b+s,E);
    I u2=sq(a)+sq(b),f=(E+sq(a)-sq(d)-b*(2*s+b))/(t+c);
    if(!(u2-Q(49,100)).neg()) return false;
    I p=(d*a-f*b)/u2,v=(f*a+d*b)/u2;
    if(!v.pos())return false;
    if(schur(p,v,u2/E,t,s))return true;
    // Also try Bernstein coefficients of the slack itself, using J(V)=0.
    I k=u2/E,p2=sq(p),k2=sq(k),V=sq(v),aa=t*p,b0=(s-aa)*(1+k*(1-p2)),c0=k*(s+aa),d0=t*(1-k*(1+p2))+2*k*s*p,e0=t*k;
    I base=1-k2*sq(1-p2),j0=sq(base)-4*k/E*sq(b0),f0=4*k2*(1+p2)*base+4*k/E*(2*b0*c0+sq(d0));
    I r=1-k2*(sq(1-p2)+2*(1+p2)*V+sq(V)),l=2*k2*(1+p2+V),g=d0-e0*V;
    I g1=4*k2*r-2*sq(l)+4*k/E*(2*sq(c0)-4*e0*g+2*sq(e0)*V);
    I R=E*a/u2-t*v,H=-E*b/u2-(aa-s);
    I f1=4*r*u2/(sq(E)*v)*(c*R-d*H);
    if(r.pos() && f1.pos() && j0.pos() && (4*j0-V*f0).pos() && (6*f1-V*g1).pos())return true;
    if(x.h>Q(119).h||!(sq(p)+sq(v)-2).neg()) return false;
    return verify(I(0,U),x,a,b,t,v,t*p-s,u2,0);
}
bool step(Edge &y,I e,I err,I left,I d,int depth){
    Edge box,end=advance(y,d,e,box);
    I x=hull(left,left+d);
    if(locate(x,box,err+Q(107,100)*x*(e-E))) {y=end;return true;}
    if(depth>7)return false;
    I half=Q(1,2)*d;
    return step(y,e,err,left,half,depth+1)&&step(y,e,err,left+half,half,depth+1);
}
// Parameter eta = (24000-i)/48000 at grid point i, decreasing in i.
bool run(int i,int j){
    if(!table[i].l || !table[j].l) throw Bad{};
    idx=i;I e=Q(24000-i,48000);E=hull(e,Q(24000-j,48000));
    I val=hull(Q(table[i].l,100000000000),Q(table[i].h,100000000000));
    I err=val-Q(table[j].l,100000000000);
    Edge y={val,0,0,1};
    int k=0;
    try{
        for(;k<2900;k+=k<200?1:2){
            if(!step(y,e,err,Q(k),k<200?Q(1):Q(2),0))break;
        }
    }catch(Bad&){}
    if(k==2900)return true;
    int w=i>=1200?10:2;
    if(j-i<=w){
        cerr<<"ERROR "<<i<<" "<<j<<" "<<k<<"\n";
        return false;
    }
    int mid=i+((j-i)/(2*w))*w;
    return run(i,mid)&&run(mid,j);
}

// The characteristic-ray checker with a parameter interval.
struct C {
    I x, y;
    C(I x = 0, I y = 0) : x(x), y(y) {}
};
C conj(C a) {
    return {a.x, -a.y};
}
C hull(C a, C b) {
    return {hull(a.x, b.x), hull(a.y, b.y)};
}
bool has(C a, C b) {
    return a.x.l < b.x.l && a.x.h > b.x.h && a.y.l < b.y.l && a.y.h > b.y.h;
}
C operator+(C a, C b) {
    return {a.x + b.x, a.y + b.y};
}
C operator-(C a) {
    return {-a.x, -a.y};
}
C operator-(C a, C b) {
    return a + -b;
}
C operator*(C a, C b) {
    return {a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x};
}
C operator*(I a, C b) {
    return {a * b.x, a * b.y};
}
I sq(C a) {
    return sq(a.x) + sq(a.y);
}
I mag(C a) {
    return rt(sq(a));
}
C operator/(C a, C b) {
    return inv(sq(b)) * (a * conj(b));
}
I param, A0, delta0;
C S(C a) {
    C z = C(1-param) - a * a;
    I re = rt(Q(1, 2) * (mag(z) + z.x));
    return {re, z.y / (2 * re)};
}
// sin and cos of s=pi/2+y for |y|<1. Errors from terms degree >=18.
struct Tr {
    C T, P;
};
Tr trig(C y) {
    if (!(sq(y) - 1).neg())
        throw Bad{};
    C cc(1), ss(1), z = -y * y;
    for (int k = 8; k > 0; --k) {
        cc = C(1) + Q(1, (2 * k) * (2 * k - 1)) * (z * cc);
        ss = C(1) + Q(1, (2 * k) * (2 * k + 1)) * (z * ss);
    }
    I e(-1, 1);
    return {cc + C(e, e), -y * ss + C(e, e)};
}
struct State {
    C u, g;
};
struct Step {
    C up, gp, upp, gpp;
};
// Along s = s0 + d tau, b = u (1 + a g) with a = r-1.
// First and second derivatives in tau.
Step rhs(Tr tr, C d, C a, State y, bool second = true) {
    auto [T, P] = tr;
    C u = y.u, b = u + u * a * y.g;
    C w = u - P, v = b - P, U0 = S(w), U1 = S(v), K = (w + v) / (U0 + U1);
    C F = (T - U0) / u;
    C du = d * (T - U0), dg = d * (K - F) * y.g;
    if (!second)
        return {du, dg, {}, {}};
    C p = 2 * T - U0, q = 2 * T - U1;
    C su = w * p / U0, sb = v * q / U1;
    C dk = (p + q + K * (su + sb)) / (U0 + U1);
    return {du, dg, d * d * (P + su),
            d * d * ((K - F) * (K - F) + dk + F * F - (P + su) / u) * y.g};
}
// Validate the full step with a Taylor enclosure, then advance.
State integrate(Tr tr, Tr trall, C d, C a, State y, I h, State *envelope = nullptr) {
    I h0 = hull(0, h), h2 = Q(1, 2) * h * h;
    Step st = rhs(tr, d, a, y, false);
    State lin = {y.u + h0 * st.up, y.g + h0 * st.gp};
    I md = h * h;
    for (int j = 0; j < 4; ++j) {
        C pad(ray(md), ray(md));
        Step f = rhs(trall, d, a, {lin.u + pad, lin.g + pad});
        State tube = {lin.u + hull(0, h2) * f.upp, lin.g + hull(0, h2) * f.gpp};
        if (has(lin.u + pad, tube.u) && has(lin.g + pad, tube.g)) {
            if (envelope)
                *envelope = tube;
            return {y.u + h * st.up + h2 * f.upp, y.g + h * st.gp + h2 * f.gpp};
        }
        md = md * 3;
    }
    throw Bad{};
}
// Integrate from pi/2 to pi/2+ix with the certified initial value.
C initial(I x) {
    C y(0, x);
    I v = A0;
    State st = {C(v), C(1)};
    int n = 32;
    for (int i = 0; i < n; ++i) {
        auto t = Q(i, n);
        st = integrate(trig(t * y), trig(hull(t, Q(i + 1, n)) * y), y, C(), st, Q(1, n));
    }
    return st.u;
}
struct Grid {
    I x;
    C u0, d;
    int n;
    array<Tr, 128> node, band;
    Grid(I x, C d, int n, C u0) : x(x), u0(u0), d(d), n(n) {
        if (n > 128)
            throw Bad{};
        for (int j = 0; j < n; ++j) {
            I t = Q(j, n), v = hull(t, Q(j + 1, n));
            node[j] = trig(C(0, x) + t * d);
            band[j] = trig(C(0, x) + v * d);
        }
    }
};
// Working in r = b/u, x0 = 1-Re r, y = Im r.
// The change in |r|^2 is (x0^2+y^2)|Z|^2+2 Re((x0^2+y^2-x0+iy) Z).
I delta(C r, C Z, bool *strict = nullptr) {
    I a = 1 - r.x, b = r.y, v = 2 * Z.x + sq(Z), A = a * v - 2 * Z.x, B = b * v - 2 * Z.y;
    // Both contributions nonpositive and their sum strictly negative
    // when r != 1. Retain the strictness flag separately.
    if (A.neg() && ((b.l >= 0 && B.neg()) || (b.h <= 0 && B.pos()))) {
        if (strict)
            *strict = true;
        I result = a * A + b * B;
        return {result.l, 0};
    }
    return a * A + b * B;
}
int verify(const Grid &G, C r, I eta) {
    auto n = G.n;
    C d = G.d, u0 = G.u0, eps = r - C(1);
    State y = {u0, C(1)}, t;
    I h = Q(1, n), rad = 4 * eta;
    C seed = r * u0;
    C hullDir = inv(mag(seed)) * seed;
    I B = 0, H = 0;
    int bad = 0;
    for (int j = 0; j < n; ++j) {
        auto tri = G.band[j];
        y = integrate(G.node[j], tri, d, eps, y, h, &t);
        C b = t.u * (C(1) + eps * t.g);
        C w = b - tri.P, root = S(w), dir = -d * root;
        C tube = w + C(ray(rad), ray(rad));
        C K = d * (w + tube) / (root + S(tube));
        B = B + h * ray(hull(K.x, -K.x));
        H = H + h * ray(hull(K.y, -K.y));
        // exp(B) <= 1 + B + 3B^2/4 for 0 <= B <= 1/2
        if (B.h > U / 2)
            return 1;
        I e = 1 + B + Q(3, 4) * sq(B);
        C a = inv(mag(dir)) * dir;
        hullDir = hull(hullDir, a);
        I cos0 = (b * conj(hullDir)).x / mag(b);
        I c = cos0 - H;
        C Z = t.g - C(1);
        I normdif = sq(t.u) * delta(r, Z);
        I proj = 2 * mag(b) * c / e - 2 * eta * sq(e);
        if (!proj.pos() || !(normdif - eta * proj).neg())
            bad = 2;
    }
    C Z = y.g - C(1);
    bool strict = false;
    I diff = delta(r, Z, &strict);
    if (!strict && !diff.neg())
        return 3;
    return bad;
}
// Longest-side bisection on r. Reject on any unverified box.
int boxes = 0;
bool tree(const Grid &g, C r, int depth) {
    if ((r.y + 2 * g.x - Q(340)+Q(1,2)*delta0).pos() || (sq(r) - 1).pos() || (sq(r) - Q(81, 100)-Q(36,100)*delta0).neg())
        return true;
    if ((r.x.h - r.x.l) < U / 20 && (r.y.h - r.y.l) < U / 20) {
        I eta = r.y.l < -U * 34 / 100 ? Q(15) : Q(10);
        try {
            if (verify(g, r, eta) == 0) {
                ++boxes;
                return true;
            }
        } catch (const Bad &) {
        }
    }
    if (depth >= 15)
        return false;
    I &m = r.x.h - r.x.l > r.y.h - r.y.l ? r.x : r.y;
    Z l = m.l, h = m.h, mid = (l + h) / 2;
    m = I(l, mid);
    if (!tree(g, r, depth + 1))
        return false;
    m = I(mid, h);
    return tree(g, r, depth + 1);
}
void rays(int a, int b) {
    param=hull(Q(24000-a,48000),Q(24000-b,48000));
    A0=hull(Q(table[b].l,100000000000),Q(table[a].h,100000000000));
    delta0=(a>=600?Q(240):a>=400?Q(130):a>=200?Q(55):a>=100?Q(20):I(0));
    constexpr int nx=80, n=32;
    for (int ix = 0; ix < nx; ++ix) {
        I x = hull(Q(120 * ix, 1000 * nx), Q(120 * (ix + 1), 1000 * nx));
        if((x+Q(15,100)*delta0-Q(120)).pos())continue;
        C u = initial(x);
        for (int s : {1, -1}) {
            Grid g(x, C(-Q(350), s * Q(300)), n, u);
            if (!tree(g, C(hull(Q(830)+Q(4,10)*delta0, 1), hull(0, s==1 ? -Q(550)+delta0 : Q(340)-Q(1,2)*delta0)), 0)) {
                cerr << "Unverified "<<a<<" - "<<b<<" sign "<<s<<" slice " << ix << " of " << nx << "\n";
                throw Bad{};
            }
        }
    }
}
int main() {
    for (int i=0; i<=8000; i+=i<1200?2:10) {
        int idx_in;
        if (!(cin>>idx_in>>table[i].l>>table[i].h) || idx_in!=i ||
            table[i].l<=0 || table[i].l>=table[i].h || table[i].h>=53000000000)
            throw Bad{};
    }
    for (int k=0; k<8000; k+=20)
        if (!run(k,k+20)) return 1;
    cout << "Verified the edge on " << nloc << " explicit spectral boxes." << endl;
    int a=0;
    for (int b: {20,40,60,80,100,140,180,200,260,320,380,400,500,600,700,800,900}) {
        rays(a,b);
        a=b;
    }
    cout << "Verified both characteristic directions in " << boxes << " boxes." << endl;
}
