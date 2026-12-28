#!/usr/bin/env python3
"""Finite bounds for Stable fractional Lawson cones that do not minimize perimeter.

Numbers in parentheses refer to equations in the accompanying paper.
interval_ap encloses the stationary equation (3). The kernel and panel
routines bound (9) cell by cell, and perimeter_slab tests the integrals
used in (11). The stability routines implement (18)-(22).

Python 3.9+, standard library only. No files, network, randomness or
floating-point decisions. Every inequality is enforced under python -O.
"""
from argparse import ArgumentParser
from math import comb, isqrt
from fractions import Fraction as F
from functools import lru_cache

S = 1 << 64


def up(a, b):
    return -(-a // b)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def interval_ap(n, j, h, s):
    """Enclose the odd stationarity sum at b=j/h, using 152 fractional bits."""
    d = n - 2
    # moments mu for current z, odd coefficients r, direct sums
    L = 1 << 152
    l = r = L
    v = j * L // h
    w = up(j * L, h)
    N = 4097
    cl = cr = L
    totalL = totalR = 0
    for i in range(1, N + 1):
        if i % 2 and i > 1:
            x = (i + n - 3) * ((i - 1) * s.denominator + s.numerator)
            y = i * (i - 1) * s.denominator
            cl = cl * x // y
            cr = up(cr * x, y)
        if i == N:
            break
        x = (d + 2 * i) * j
        y = i * (h - 2 * j)
        z = h * (d + i)
        nl = (x * v + y * l) // z
        nr = up(x * w + y * r, z)
        if i % 2:
            totalL += min((v - nr) * cl, (v - nr) * cr)
            totalR += max((w - nl) * cl, (w - nl) * cr)
        l, r, v, w = v, w, nl, nr
    # (1-b) times G was being summed
    lam = F(d, 2)
    D = 2 * F(h - j, h)
    Z = F(1, 60) if n == 8 else F(3, 256)
    # B(lambda+1,lambda)=Z (times pi for n=7)
    al = ar = 1 / ((lam + 1) * Z * D ** int(lam + 1))
    if n == 7:
        root = isqrt(D.numerator * L * L // D.denominator)
        al *= F(L * 1000000, (root + 1) * 3141593)
        ar *= F(L * 1000000, root * 3141592)
    al = int(al * L)
    ar = up(ar.numerator * L, ar.denominator)
    for i in range(1, N + 1):
        al = al * 2 * i // (2 * i + d + 2)
        ar = up(ar * 2 * i, 2 * i + d + 2)
    # two-step telescoping of cl*al
    for off, sign in [(-3, -1), (3, 1)]:

        def test(i):
            return sign * (
                (i + off - 1 + s) * (i + lam + 2) * (i + lam + 3)
                - (i + off + 2) * (i + n - 1) * (i + 1 + s)
            )

        require(test(N) > 0 and test(N + 1) >= test(N), "tail")
    b = F(j, h)
    rr = (N + n - 1) * (N + 1 + s) / ((N + 1) * (N + 2)) * (1 - 2 * b) ** 2
    require(rr < 1 and b > 0 and b < F(1, 2), "negative tail ratio")
    neg = F(cr, L) * (1 - 2 * b) ** N / (1 - rr)
    lower = (
        F(totalL, L**2) / (1 - b)
        + F(cl * al, L**2)
        * (N - 3)
        / (1 - s)
        * (1 - (lam - 1) * (lam + 1) / D / (N + lam + 2))
        - neg
    )
    upper = F(totalR, L**2) / (1 - b) + F(cr * ar, L**2) * (N + 3) / (1 - s)
    require(lower <= upper, "stationary bounds")
    return lower, upper


# Stability coefficients and derivative bounds


def downF(q):
    return (q.numerator * S) // q.denominator


def upF(q):
    return up(q.numerator * S, q.denominator)


def H0(n, s, N):
    A = F(n - 2, 2)
    B = s / 2
    C = (n + s) / 4
    D = C * C - A - B - A * B
    return (D * N - A * B) / (N + C * C - A * B), D


def rlist(n, s, N):
    """R_1 through R_N by backward propagation from (19)."""
    H, D = H0(n, s, N)
    require(H <= D < N, "gamma quotient bracket")
    lo = downF(N / (N - H))
    hi = upF(N / (N - D))
    rows = [(lo, hi)]
    u = s.numerator
    v = s.denominator
    for k in range(N - 1, 0, -1):
        num = k * (4 * k * v + n * v + u) ** 2
        den = 4 * v * (k + 1) * (2 * k + n - 2) * (2 * k * v + u)
        lo = lo * num // den
        hi = up(hi * num, den)
        rows.append((lo, hi))
    return rows[::-1]


def wlist(n, s, N):
    u = s.numerator
    v = s.denominator
    lo = hi = S
    rows = []
    for k in range(N):
        num = (4 * k * v + n * v + u) ** 2
        den = 8 * v * v * (k + 1) * (2 * k + n - 1)
        lo = lo * num // den
        hi = up(hi * num, den)
        rows.append((lo, hi))
    return rows


def stable8():
    vals = []
    N = 256
    for i in range(32):
        l = F(i, 32)
        r = F(i + 1, 32)
        L = wlist(8, l, N)
        U = wlist(8, r, N)
        R = rlist(8, r, N)
        H, D = H0(8, r, N)
        require(H > 0 and R[-1][0] >= S, "tail sign")
        total = -S
        for k in range(N - 1):
            d = R[k][0] - S
            total += L[k][0] * d // (2 * S) if d >= 0 else 5 * U[k][1] * d // (4 * S)
        total += downF(F(L[-1][0], S) * H / (1 - l))
        require(total * 5 > 4 * S, ("8D stability", i, total))
        vals.append(total)
    return min(vals)


def derivative7():
    """Bound (22) from above on each order slab, including the omitted tail."""
    res = []
    N = 2048
    for i in range(44):
        l = F(i, 64)
        r = l + F(1, 64)
        C = (7 + l) / 4
        B = r / 2
        D = H0(7, l, N)[1]
        x = y = S
        h = total = 0
        # psi'(t) > 1/t + 1/(2t^2)
        for k in range(1, N):
            h += up(256 * S, (k - 1) * 256 + 7 * 64 + i)
            c = 256 * k + 7 * 64 + i
            b = 256 * k + 2 * (i + 1)
            g = k * (c - b) * (4 * b * c + 256 * (b + c)) * S // (2 * b * c * (b + c))
            v = up(D.numerator * h, D.denominator) - g
            if v >= 0:
                total += up(5 * y * v, 4 * S)
            elif k == 1:
                total += up(17 * x * v, 20 * S)
            else:
                total += up(x * v, 2 * S)
            den = 256 * (k + 1) * (k + 3)
            x = x * (2 * k + 5) * (128 * k + i) // den
            y = up(y * (2 * k + 5) * (128 * k + i + 1), den)
        h += up(256 * S, (N - 1) * 256 + 7 * 64 + i)
        delta = ((F(1, 2) - B) * N - F(5, 2) * B) / (N + 3)
        require(D > 0 and delta > 0, "derivative tail")
        total += upF(F(5 * N * y, 4 * S) * D * (F(h, S) + 1 / delta) / delta)
        require(10 * total < -S, ("shape monotonicity", i, total))
        res.append(total)
    return max(res)


def moment7(j, N):
    h = 1000000
    m = [(S, S), (j * S // h, up(j * S, h))]
    for i in range(1, 2 * N):
        a = (5 + 2 * i) * j
        b = i * (h - 2 * j)
        d = h * (5 + i)
        m.append(
            ((a * m[-1][0] + b * m[-2][0]) // d, up(a * m[-1][1] + b * m[-2][1], d))
        )
    return m


def bracket(s, center, err, N=4096):
    j = center - err
    h = 10**6
    require(
        interval_ap(7, j, h, s)[1] < 0 and interval_ap(7, j + 2 * err, h, s)[0] > 0,
        "enclose angle",
    )
    m = moment7(j, N)
    v = moment7(j + 2 * err, N)
    R = rlist(7, s, N)
    W = wlist(7, s, N)
    low = high = -S
    gl = gr = S
    for k in range(1, N):
        gl = gl * (2 * k - 1) // (2 * k + 4)
        gr = up(gr * (2 * k - 1), 2 * k + 4)
        a = m[2 * k][0] + min(
            0, (m[2 * k - 1][0] - m[2 * k][1]) * 2 * k * 2 * err // (h - j)
        )
        b = max(m[2 * k][1], v[2 * k][1])
        require(R[k - 1][0] >= S and a > 0, "positive summand")
        low += a * (R[k - 1][0] - S) * W[k - 1][0] // (S * gr)
        high += up(b * (R[k - 1][1] - S) * W[k - 1][1], S * gl)
    H, D = H0(7, s, N)
    tau = (1 - s) / 2
    delta = (tau * N - F(5, 4) * s) / (N + 3)
    # uniform density estimates on this tiny angle range
    require(70000 <= j and j + 2 * err <= 71000 and H > 0 and delta > 0, "tail")
    # z>=0, shifted positive half. upper from negative shift via exponential suppression
    gl = gl * (2 * N - 1) // (2 * N + 4)
    require(
        F(1, 4) * F(100, 93) ** 5 * (1 - F(1, 4) * F(5, 2 * N + 6)) ** 2
        > F(599, 1000) ** 2,
        "M low",
    )
    require(
        F(1, 4) * F(1000, 929) ** 5 < F(602, 1000) ** 2
        and F(86, 100) ** (2 * N) * S * 1000 < gl,
        "M high",
    )
    low += downF(F(599, 1000) * H * F(W[-1][0] * R[-1][0], S * S) / tau)
    high += upF(F(603, 1000) * D * F(W[-1][1] * R[-1][1], S * S) / delta)
    return low, high


def outer_dimensions(n):
    N = 256
    bounds = []
    J = 32
    for i in range(J):
        l = F(i, J)
        r = l + F(1, J)
        L = wlist(n, l, N)
        U = wlist(n, r, N)
        if n == 9:
            R = rlist(n, r, N)
            total = -S
            for k in range(N - 1):
                d = R[k][0] - S
                if k >= 1:
                    require(d > 0, "positivity in n>=9")
                total += L[k][0] * d // (2 * S) if d >= 0 else 2 * U[k][1] * d // S
            require(H0(n, r, N)[0] > 0, "tail")
        else:
            D = H0(n, l, N)[1]
            if D <= 0:
                continue
            A = F(n - 2, 2)
            B = r / 2
            d = F(n - 1, 2)
            R = rlist(n, l, N)
            total = -S
            mul = 1 if n in (3, 6) else 2
            for k in range(N - 1):
                total += up(mul * U[k][1] * max(R[k][1] - S, 0), S)
            epsilon = ((d - A - B) * N - A * B) / (N + d)
            require(epsilon > 0, "tail")
            total += upF(mul * D * F(U[-1][1] * R[-1][1], S * S) / epsilon)
        bounds.append(total)
    return min(bounds) if n == 9 else max(bounds) if bounds else -S


# Decimal centers are guesses only. Each endpoint used below must pass the
# stationarity comparison before its angle interval can be used.


B7 = {
    0: 79033,
    4: 77554,
    8: 76048,
    12: 74513,
    16: 72948,
    24: 69722,
    32: 66357,
    40: 62838,
    48: 59144,
    64: 51136,
    80: 42068,
    96: 31478,
    112: 18429,
}
B8 = {
    0: 67378,
    1: 67056,
    2: 66733,
    3: 66408,
    4: 66082,
    6: 65425,
    8: 64762,
    10: 64094,
    12: 63420,
    15: 62397,
    18: 61360,
    21: 60308,
    24: 59241,
    28: 57793,
    32: 56315,
    36: 54806,
    40: 53264,
    48: 50070,
    56: 46716,
    64: 43178,
    76: 37459,
    88: 31112,
    100: 23908,
    112: 15419,
}


PLAN = {
    7: [(0, 16, 4, 256), (16, 48, 8, 256), (48, 112, 16, 256), (112, 128, 16, 256)],
    8: [
        (0, 4, 1, 1280),
        (4, 12, 2, 1152),
        (12, 24, 3, 896),
        (24, 40, 4, 640),
        (40, 64, 8, 448),
        (64, 112, 12, 384),
        (112, 128, 16, 384),
    ],
}

# Finite competitor. Fixed point with unit 2^(-64).


def rootceil(x):
    return isqrt(x - 1) + 1 if x else 0


def power(x, j, B=128, hi=False):
    # x in [0,1] or larger, dyadic exponent j/B
    require(x >= 0 and j >= 0 and B > 0 and B & (B - 1) == 0, "power domain")
    ans = S
    while j >= B:
        ans = up(ans * x, S) if hi else ans * x // S
        j -= B
    while j:
        x = rootceil(x * S) if hi else isqrt(x * S)
        B //= 2
        if j >= B:
            ans = up(ans * x, S) if hi else ans * x // S
            j -= B
    return ans


G = 128


@lru_cache(maxsize=12)
def hyper(n, i):
    """Tabulate lower tangents and upper chords for the last factor of (8)."""
    # F(lambda,lambda-c;2lambda;y) for s=i/128
    K = 16384
    ll = [S]
    rr = [S]
    for j in range(K):
        num = (2 * j + n - 2) * (256 * j + 128 * (n - 4) - i)
        den = 512 * (j + 1) * (n - 2 + j)
        ll.append(ll[-1] * num // den)
        rr.append(up(rr[-1] * num, den))
    vals = []
    for m in range(G + 1):
        x = S - S * m * m // (G * G)
        top = min(K, up(18 * G * G, m * m)) if m else K
        lo = 0
        hi = up(60 * S, top)
        der = 0
        for j in range(top - 1, -1, -1):
            der = (der * x >> 64) + lo
            lo = (lo * x >> 64) + ll[j]
            hi = up(hi * x, S) + rr[j]
        vals.append((x, lo, hi, der))
    return tuple(
        (
            vals[m + 1][0],
            vals[m + 1][1],
            vals[m + 1][2],
            vals[m + 1][3],
            up((vals[m][2] - vals[m + 1][2]) * S, vals[m][0] - vals[m + 1][0]),
        )
        for m in range(G)
    )


@lru_cache(maxsize=12)
def mantissa(i, hi):
    # Enclose w^-c for 1<=w<2, with w dyadic nodes
    return [
        power(up(2048 * S, m) if hi else (2048 * S) // m, 256 + i, 256, hi)
        for m in range(2048, 4097)
    ], [power(S >> m, 256 + i, 256, hi) for m in range(64)]


def kernel(n, i, l, r, hi):
    require(n in (7, 8) and 0 <= i <= 128, "kernel parameters")
    H = hyper(n, i)
    mp, ep = mantissa(i, hi)
    u = S - l
    v = S - r
    if hi:

        def evalhi(w):
            # fixed w. Lower tangent to 4q+(1-q)^2*w and maximum y
            D = 4 * l + (u * u * w + min(0, (4 * S * S - 2 * u * w) * (r - l))) // (
                S * S
            )
            Y = up(4 * r * S, 4 * r + (v * v * w >> 128))
            m = min(G - 1, isqrt((S - Y) * G * G) >> 32)
            y0, lo, h0, d, sl = H[m]
            h = h0 + up((Y - y0) * sl, S)
            require(D > 0 and y0 <= Y <= S and w >= S, "kernel upper")
            j = w.bit_length() - 65
            f = mp[(w >> (53 + j)) - 2048]
            val = up(h * f * ep[j], S * S)
            if n == 8:
                return up(val * S**3, D**3)
            return up(val * S**3, D * D * isqrt(D * S))

        return evalhi

    def evallo(w):
        D = max(4 * l + up(u * u * w, S * S), 4 * r + up(v * v * w, S * S))
        Y = 4 * l * S // (4 * l + up(u * u * w, S * S))
        m = min(G - 1, isqrt((S - Y) * G * G) >> 32)
        y0, lo, h0, d, sl = H[m]
        h = lo + ((Y - y0) * d >> 64)
        j = w.bit_length() - 65
        require(D > 0 and y0 <= Y <= S and w >= S, "kernel lower")
        if j >= 64:
            return 0
        f = mp[up(w, 1 << (53 + j)) - 2048]
        val = h * f * ep[j] >> 128
        if n == 8:
            return val * S**3 // D**3
        return val * S**3 // (D * D * rootceil(D * S))

    return evallo


def t_mom(t, h):
    # integral from zero of J_h(t) t^j, h in units 1/4096
    l = power(t, 4096 - h, 4096)
    r = power(t, 4096 - h, 4096, True)
    f = t
    ans = []
    for j in range(1, 4):
        d = 4096 * j - h
        a = (l * 4096 * j - f * d) * 4096 // (d * j * h)
        b = up((r * 4096 * j - f * d) * 4096, d * j * h)
        ans.append((a, b))
        l = l * t // S
        r = up(r * t, S)
        if j < 3:
            require(f * t % S == 0, "exact integer monomial")
        f = f * t // S
    return ans


def partitions(i, j, k, J):
    h0 = (256 - j) * 32 // k
    h1 = up((256 - i) * 32, k)
    require(h0 > 0 and h1 < 4096, "h")
    require(J in (16, 32, 64, 128), "dyadic partition")
    grid = [S - up(S * z**3, J**3) for z in range(J, -1, -1)]
    W = []
    for h in (h0, h1):
        rows = []
        prev = t_mom(0, h)
        for t in grid[1:]:
            cur = t_mom(t, h)
            rows.append(tuple((a - d, b - c) for (a, b), (c, d) in zip(cur, prev)))
            prev = cur
        W.append(rows)
    bins = []
    for t, u, sml, big in zip(grid, grid[1:], W[0], W[1]):
        (w, wr), (z, zr), (p, pr) = sml
        # E[1-t], E[(1-t)^2] upper numerators
        y = wr - z
        y2 = wr - 2 * z + pr
        require(w > 0 and y >= 0 and y2 >= 0, "J density")
        (a, b), (c, d), (e, f) = big
        bins.append((t, u, w, y, y2, a, b, c, d, e, f))
    return bins


@lru_cache(None)
def bound_b(n, i, side):
    b = (B7 if n == 7 else B8)[i] + side * 40
    require(0 < b < (80000 if n == 7 else 68000), "small latitude")
    x, y = interval_ap(n, b, 10**6, F(i, 128))
    require((side == 1 and x > 0) or (side == -1 and y < 0), ("aperture", n, i, side))
    return up(b * S, 10**6 - b) if side == 1 else b * S // (10**6 - b)


def qsums(q, k, upward):
    # 1+...+q^(k-2), 1+q^(k-1), q^(k-1)
    z = S
    w = S
    for j in range(1, k):
        w = up(w * q, S) if upward else w * q // S
        if j < k - 1:
            z += w
    return z, S + w, w


def qbound(n, i, j, l, r, al, ar, bins):
    """Bound P from above and M,N from below on l <= q <= r < 1, as in (9)."""
    k = n - 2
    hi = kernel(n, i, l, r, True)
    lo = kernel(n, j, l, r, False)
    u = S - l
    v = S - r
    zl, bl, wl = qsums(l, k, False)
    zr, br, wr = qsums(r, k, True)
    A = l * zl // S
    C = S + up(r * zr, S)
    g = up(r * br, v)
    gg = up(2 * r * S, v)
    P = M = B = 0  # B accumulates the third integral N in (9).
    old = hi(S + al)
    for t, x, w, y, y2, a, b, c, d, e, f in bins:
        new = hi(S + ((al * (S * S + A * x) ** 2) >> 256))
        if not A:
            P += b * old
        else:
            den = (x - t) * (2 * S * S + A * (t + x))
            # right secant numerator 2*(E[t]-t0 E[1])+A*(E[t^2]-t0^2 E[1])
            low = max(
                0, (2 * S * S * (c * S - t * b) + A * (e * S * S - t * t * b)) // den
            )
            high = min(
                b, up(2 * S * S * (d * S - t * a) + A * (f * S * S - t * t * a), den)
            )
            require(0 <= low <= high <= b, "secant")
            P += (b - low) * old + high * new
        old = new
        # weighted mean square, then Jensen
        M += w * lo(S + up(ar * (C * C * w + 2 * C * g * y + g * g * y2), S * S * w))
        loT = S - x
        hiT = S - t
        B += (x - t) * lo(
            S
            + up(
                ar
                * (
                    3 * S**4
                    + 3 * S * S * gg * (loT + hiT)
                    + gg * gg * (loT**2 + loT * hiT + hiT**2)
                ),
                3 * S**4,
            )
        )
    P = up(P * zr * zr, S**3)
    M = M * bl * bl // (S * u * u)
    d = (S - power(l, 256 - i, 128, True)) * k * 128 * S // (u * (256 - i))
    B = 2 * wl * d * B // (S * S * u)
    return P, M, B


def close_q(n, i, j, l, al, ar, bins):
    """Use (13) for the last cell, avoiding division by 1-q at q=1."""
    k = n - 2
    u = S - l
    P = 0
    hi = kernel(n, i, l, S, True)
    lo = kernel(n, j, l, S, False)
    zl, bl, wl = qsums(l, k, False)
    A = l * zl // S
    for t, x, w, y, y2, a, b, c, d, e, f in bins:
        P += b * hi(S + ((al * (S * S + A * t) ** 2) >> 256))
    P = up(P * (k - 1) ** 2, S)
    d = (S - power(l, 256 - i, 128, True)) * k * 128 * S // (u * (256 - i))
    M = B = 0  # B accumulates the lower bound for N in (13).
    for z in range(1, 2049):
        y = z * S // 32
        if y * u > S * S:
            break
        M += (2 * z - 1) * lo(S + up(ar * (k * S + 2 * y) ** 2, S * S))
        B += lo(S + up(ar * (S + 2 * y) ** 2, S * S))
    return P, M * bl * bl // (2048 * S * S), B * wl * d // (16 * S * S)


def perimeter_slab(n, i, j, N, J, end):
    """Check every right-hand integral at the left order for one slab (Section 4.3)."""
    k = n - 2
    al = bound_b(n, j, -1) if j < 128 else 0
    ar = bound_b(n, i, 1)
    bins = partitions(i, j, k, J)
    # Traverse q cells from the right. Round 1-q up and merge the end cells.
    res = 0
    cummax = -(10**10) * S
    require(0 <= i < j <= 128 and 0 <= end < N - 1, "cell geometry")
    for z in range(end + 1, N + 1):
        u = up(S * z * z, N * N)
        v = up(S * (z - 1) ** 2, N * N) if z > end + 1 else 0
        l = S - u
        r = S - v
        row = (
            qbound(n, i, j, l, r, al, ar, bins)
            if v
            else close_q(n, i, j, l, al, ar, bins)
        )
        P, M, B = row
        require(0 <= l < r <= S and min(P, M, B) >= 0, "bounds")
        val = P - M - B + up(S, 200)  # keep a uniform 1/200 reserve
        dwl = max(0, power(u, 128 - i) - power(v, 128 - i, 128, True))
        dwr = power(u, 128 - i, 128, True) - power(v, 128 - i)
        L = power(l, i) * dwl // S
        R = up(power(r, i, 128, True) * dwr, S)
        res += up(val * (R if val > 0 else L), S)
        cummax = max(cummax, res)
        require(res < 0, ("weighted suffix", n, i, j, z, res))
    require(res * 50 < -S, ("whole interval", n, i, j, res))
    return res, cummax


def radial_replay():
    """Compare direct Taylor differences with the three-integral reduction
    on polynomial second derivatives. These controls are not quadrature."""
    count = 0
    for n in (7, 8):
        for den in (2, 3, 5):
            for num in range(1, den):
                s = F(num, den)
                k = n - 2
                L = n - s
                h = L / k - 1
                q = F(3, 4) ** den
                qL = F(3, 4) ** (n * den - num)
                U = 1 - q
                V = 1 + q
                C = 1 - q**k
                mean_w = 1 - qL - (q**k - qL) * (1 + h) / h
                D = C - mean_w
                for j in range(7):
                    # F''(w)=w^j. The scaled outer integral has density
                    # (1+h)t^(-2-h) and starts at the quadratic term.
                    def primitive(x):
                        return x ** (j + 2) / ((j + 1) * (j + 2))

                    def slope(x):
                        return x ** (j + 1) / (j + 1)

                    def direct(x):
                        val = -primitive(x) + (x - mean_w) * slope(x)
                        for m in range(2, j + 3):
                            val += (
                                (1 + h)
                                * comb(j + 2, m)
                                * x ** (j + 2 - m)
                                * (C - x) ** m
                                / ((j + 1) * (j + 2) * (m - 1 - h))
                            )
                        return val

                    def transferred(x):
                        return (C - x) ** 2 * sum(
                            comb(j, i)
                            * x ** (j - i)
                            * (C - x) ** i
                            / ((i + 1) * (i + 1 - h))
                            for i in range(j + 1)
                        )

                    require(
                        direct(U) - direct(V)
                        == transferred(U) - transferred(V) - D * (slope(V) - slope(U)),
                        "radial identity",
                    )
                    count += 1
    return count


def machinp():
    def bound(x):
        t = sum(F((-1) ** i, (2 * i + 1) * x ** (2 * i + 1)) for i in range(12))
        return t, t + F(1, 25 * x**25)

    l, r = bound(5)
    a, b = bound(239)
    require(
        3141592 < 10**6 * (16 * l - 4 * b) < 10**6 * (16 * r - 4 * a) < 3141593,
        "Machin bounds",
    )


def main():
    parser = ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--refine", action="store_true",
        help="Repeat the comparison with 32 height panels and a different radial mesh.",
    )
    options.add_argument(
        "--small-order", action="store_true",
        help="Only check the finite comparison disproving universal minimality, 0<s<=1/32.",
    )
    args = parser.parse_args()
    machinp()
    controls = radial_replay()
    require(controls == 98, "polynomial control count")
    print("Polynomial controls:", controls)
    if args.small_order:
        print("7D comparison on (0,1/32], shifted total and suffix bounds (billionths)")
        a, b = perimeter_slab(7, 0, 4, 256, 16, 3)
        print(up(a * 10**9, S), up(b * 10**9, S))
        print("PASS. Small-order comparison only. See Sections 2-5 of the paper.")
        return
    for n in (3, 4, 5, 6):
        require(outer_dimensions(n) * 4 < -S, ("unstable", n))
    require(outer_dimensions(9) > S and rlist(10, F(1), 256)[0][0] > S, "high dimensions")
    print("Axial sign estimates in dimensions 3-6 and >=9 passed.")
    eight = stable8()
    seven = derivative7()
    print("8D normalized Hardy gap lower bound (millionths)", eight * 10**6 // S)
    print("7D normalized derivative upper bound (millionths)", up(seven * 10**6, S))
    require(bound_b(7, 0, 1) > 0 and bound_b(8, 0, 1) > 0, "latitude range")
    for u, x, sign in [(176, 70326, 1), (178, 70221, -1)]:
        a, b = bracket(F(u, 1000), x, 25)
        require(a <= b and min(a * sign, b * sign) * 1000 > S, "7D stability bracket")
        print("7D gap at %d/1000 (millionths)" % u, a * 10**6 // S, up(b * 10**6, S))
    for n, steps in PLAN.items():
        stop = 0
        rows = 0
        cells = 0
        worst = -(10**10) * S
        tail = worst
        for first, last, step, N in steps:
            if args.refine:
                N = N + N // 3 + 23
                end = N // 14 - 1 if first >= 40 else 6
                panels = 32
            else:
                end = N // 16 - 1 if first >= 40 else 3
                panels = 16
            for i in range(first, last, step):
                require(i == stop, "gap in order cover")
                stop = i + step
                res, cm = perimeter_slab(n, i, stop, N, panels, end)
                worst = max(worst, res)
                tail = max(tail, cm)
                rows += 1
                cells += N - end
        require(stop == 128, "incomplete cover")
        print(
            "%dD: %d slabs, %d cells, largest shifted bounds for whole integral and suffixes (billionths)"
            % (n, rows, cells),
            up(worst * 10**9, S),
            up(tail * 10**9, S),
            flush=True,
        )
    print(
        "PASS. Finite inequalities only. Analytic reductions and infinite tails are proved in the paper."
    )


if __name__ == "__main__":
    main()
