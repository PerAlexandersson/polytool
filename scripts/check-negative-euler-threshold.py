#!/usr/bin/env python3
"""Prove the two bounds in doc/negative-euler-threshold.md with integers."""

from fractions import Fraction
from math import comb


# Bernstein coefficients before a common rescaling to make T(1) = 1.
COEFFICIENTS = [
    1148795253124794722397792052291112311,
    1142305064391251707914187358890858311,
    1135553908123896673379210830733135313,
    1128535889395997681628661295759496678,
    1121245692284624999258181558719509218,
    1113678686411915738909137554193989243,
    1105831039623216040905905086957848561,
    1097699835632417188702067555855946208,
    1089283195077652164552389083133814812,
    1080580398008003730410303899773904477,
    1071592005375796162130211028894787757,
    1062319976656834359821590484560294534,
    1052767780286378165627619678631940253,
    1042940493212102602322703046975268957,
    1032844885563543337264985393469994284,
    1022489486262455633599761055179137090,
    1011884625394782892376396931107127086,
    1001042449376219781123198876022872436,
    989976905407008118380130124449026877,
    978703692452253504279009630887875681,
    967240177005716439332620753204564067,
    955605273175061771447654821826131585,
    943819288108218718252977387950965923,
    931903735375190466772364239770473623,
    919881120504899861216577708072888425,
    907774704316898578479506039533264959,
    895608250839376139068988357433510461,
    883405767355578041313882832582705413,
    871191244391851586721184496410540766,
    858988403240868617029337774905075082,
    846820457943742712137277172828342919,
    834709897626288868078214546184595292,
    822678293814739594289818606668871284,
    810746135970195639319924437175230817,
    798932697094835537208290315311415641,
    787255929970984239573764606731387160,
    775732393464814168269415368620849779,
    764377207400441511287811677704573725,
    753204033803940846705904016178102400,
    742225081827048516373166034455748426,
    731451133369672827162237970820845377,
    720891586302487745745542112810782943,
    710554512215217623725398126977883982,
    700446725751256109635338387969938361,
    690573862805229725162630122459537847,
    680940465130543666865861772463988184,
    671550069206529775563681433474416578,
    662405297531728426924069949246304084,
    653507950827666433402438492340524872,
]


# A list of length n+1 represents (1+x)^n p(x/(1+x)) in ascending
# powers of x. The degree bound n matters even when p is constant.
def unit(n):
    return [comb(n, i) for i in range(n + 1)]


def scale(p, k):
    return [k * c for c in p]


def add(p, q):
    if len(p) != len(q):
        raise ValueError("different degrees")
    return [a + b for a, b in zip(p, q)]


def multiply(*factors):
    p = [1]
    for q in factors:
        product = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                product[i + j] += a * b
        p = product
    return p


def certify_positive(p, depth=0):
    """Subdivide z in half until all Bernstein coefficients are positive."""
    if min(p) > 0:
        return 1
    if depth >= 5 or min(p[0], p[-1]) <= 0:
        raise ValueError("failed strict positivity check")
    n = len(p) - 1
    # In x these are (2+x)^n p_hat(x/(2+x)) and p_hat(1+2x),
    # where p_hat denotes the stored polynomial.
    left = [2 ** (n - j) * sum(p[i] * comb(n - i, j - i) for i in range(j + 1))
            for j in range(n + 1)]
    right = [2 ** j * sum(p[i] * comb(i, j) for i in range(j, n + 1))
             for j in range(n + 1)]
    return certify_positive(left, depth + 1) + certify_positive(right, depth + 1)


def check(coefficients):
    d = len(coefficients) - 1
    if min(coefficients) <= 0:
        raise ValueError("V must be positive")
    # Integrate 2(1-z)V in the Bernstein basis. The last coefficient
    # supplies the common denominator of V, T, U=T/z and L=2-T.
    partial = [0]
    for i, a in enumerate(coefficients + [0]):
        partial.append(partial[-1] + 2 * (d + 1 - i) * a)
    den = partial[-1]
    v = [comb(d, i) * a * (d + 1) * (d + 2) for i, a in enumerate(coefficients)]
    t = [comb(d + 2, i) * a for i, a in enumerate(partial)]
    u = t[1:]
    ell = add(scale(unit(d + 2), 2 * den), scale(t, -1))
    b = Fraction(den, v[-1])
    h = add(scale(v, b.numerator), scale(unit(d), -b.denominator * den))
    if h[-1] != 0:
        raise ValueError("missing factor 1-z")
    # Divide by 1-z, then elevate W to degree d. Its denominator
    # is den * b.denominator. Clear all denominators before comparing.
    w = multiply(h[:-1], unit(1))
    q = 10**26
    middle = multiply([2, 1], v, v, unit(2 * d + 2))
    for sign in (-1, 1):
        bound = add(scale(w, q), scale(v, sign * b.denominator))
        if min(bound) <= 0:
            raise ValueError("cannot square a bound of unknown sign")
        diff = add(multiply(bound, bound, u, ell),
                   scale(middle, -(b.denominator * q * den)**2))
        pieces = certify_positive(scale(diff, sign))
        print(f"sign {sign:+d} verified on {pieces} subinterval(s)")
    return b - Fraction(1, q), b + Fraction(1, q)


if __name__ == "__main__":
    lo, hi = check(COEFFICIENTS)
    lower = "1.7454219730979334078652998"
    upper = "1.7454219730979334078652999"
    if not (1 < lo < hi and Fraction(lower) < hi**2 / (hi**2 - 1)
            < lo**2 / (lo**2 - 1) < Fraction(upper)):
        raise ValueError("incorrect enclosure")
    print(f"{lower} < m_c < {upper}")
