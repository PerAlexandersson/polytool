// Validate continuation rays in the m=2 negative lag Eulerian proof.
// Build with g++ -O3 -std=c++17 check-negative-euler-rays.cpp -o check-rays.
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
C S(C a) {
    C z = C(Q(1, 2)) - a * a;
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
    I v = hull(Q(52422897820, 100000000000), Q(52422897835, 100000000000));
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
    if ((r.y + 2 * g.x - Q(340)).pos() || (sq(r) - 1).pos() || (sq(r) - Q(81, 100)).neg())
        return true;
    if ((r.x.h - r.x.l) < U / 30 && (r.y.h - r.y.l) < U / 30) {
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
int main() {
    constexpr int nx = 80, n = 32;
    for (int ix = 0; ix < nx; ++ix) {
        I x = hull(Q(120 * ix, 1000 * nx), Q(120 * (ix + 1), 1000 * nx));
        C u = initial(x);
        for (int s : {1, -1}) {
            Grid g(x, C(-Q(350), s * Q(300)), n, u);
            if (!tree(g, C(hull(Q(830), 1), hull(0, Q(s == 1 ? -550 : 340))), 0)) {
                cerr << "Unverified box in slice " << ix << " of " << nx << "\n";
                return 1;
            }
        }
    }
    cout << "Verified both characteristic directions in " << boxes << " boxes.\n";
}
