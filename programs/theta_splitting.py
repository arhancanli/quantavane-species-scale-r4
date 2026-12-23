"""Second calculation: theta-function splitting, finite differences along geodesics, and one-loop integrals over the fundamental domain.
No Bessel functions and no Fourier expansion. Needs numpy; under one second. Metric: action R - |d phi|^2, on SL(n)/SO(n) (1/4) tr (M^-1 dM)^2."""
import itertools, math
import numpy as np
pi = math.pi; G = 0.5772156649015329; Z3 = 1.2020569031595942854; bad = 0
def ck(name, v, w, tol):
    global bad
    ok = abs(v - w) <= tol; bad += not ok
    print(f"  {name:70s} {v:.8g} (expected {w:.8g}) {'ok' if ok else 'FAILED'}")
xg, wg = np.polynomial.legendre.leggauss(40)
def nodes(a, b): return (b - a) / 2 * xg + (a + b) / 2, (b - a) / 2 * wg
A = [nodes(1, 3), nodes(3, 14), nodes(14, 60)]; t = np.concatenate([a[0] for a in A]); w = np.concatenate([a[1] for a in A])
half = lambda it: np.array([v for v in it if any(v) and next(x for x in v if x) > 0], float)
V3 = half(itertools.product(range(-9, 10), repeat=3)); V4 = half(itertools.product(range(-3, 4), repeat=4))
V5 = half(v for v in itertools.product(range(-7, 8), *[range(-2, 3)] * 4) if .2**.8 * v[0]**2 + .9 * sum(x * x for x in v[1:]) < 9)
def I(M, s, V):      # int_1^inf (theta_M - 1) t^(s-1) + (theta_{1/M} - 1) t^(n/2-s-1) dt
    n = len(M); o = 0
    for m, p in ((M, s - 1), (np.linalg.inv(M), n / 2 - s - 1)):
        q = np.einsum('ij,jk,ik->i', V, m, V); q = q[q < 9.]; o += 2 * (np.exp(-pi * np.outer(q, t)).sum(0) * t**p * w).sum()
    return o
def ep(M, s, V): n = len(M); return pi**s / math.gamma(s) * (I(M, s, V) - 1 / s - 1 / (n / 2 - s))
E3 = lambda M: 2 * pi * (I(M, 1.5, V3) - 2 / 3 + math.log(4 * pi) - G)          # regularised, constant of 2310.07213, eq. 3.56
E4 = lambda M: ep(M, 1., V4)
E5 = lambda M: ep(M, 1.5, V5)                                                    # F_7
def basis(n):        # orthonormal for (1/4) tr X^2
    B = []
    for i in range(n):
        for j in range(i): X = np.zeros((n, n)); X[i, j] = X[j, i] = math.sqrt(2); B.append(X)
    for k in range(1, n): d = np.array([1.] * k + [-k] + [0] * (n - k - 1)); B.append(np.diag(d * 2 / math.sqrt((d * d).sum())))
    return B
def ex(X, h): l, u = np.linalg.eigh(X); return (u * np.exp(h * l)) @ u.T
def gl(f, M, h):     # value, |grad f|^2, Laplacian
    g = np.linalg.cholesky(M); f0 = f(M); a = b = 0
    for X in basis(len(M)):
        p, m = f(g @ ex(X, h) @ g.T), f(g @ ex(X, -h) @ g.T); a += ((p - m) / 2 / h)**2; b += (p + m - 2 * f0) / h**2
    return f0, a, b

print("D = 8")
c = 2**(-2 / 3); e = 2**(-4 / 3)
ck("regularised SL(3) series at the cubic point (2310.07213)", E3(np.eye(3)), 9.13479, 6e-6)
ck("at A3 (2310.07213)", E3(c * np.array([[2, -1, 0], [-1, 2, -1], [0, -1, 2.]])), 8.79961, 6e-6)
ck("Laplacian at the cubic point: 8 pi", gl(E3, np.eye(3), 3e-3)[2], 8 * pi, 2e-3)
def rU(a, b): q = np.exp(2j * pi * (a + 1j * b)); return -2 * pi * math.log(math.exp(-pi * b / 3) * abs(np.prod([1 - q**n for n in range(1, 40)]))**4)
def gU(a, b, inv, h=1e-4):       # |grad|^2 in U of -2 pi log |eta(U)|^4, with -2 pi log U_2 if inv
    k = lambda a, b: rU(a, b) - (2 * pi * math.log(b) if inv else 0)
    return 2 * b * b * (((k(a + h, b) - k(a - h, b)) / 2 / h)**2 + ((k(a, b + h) - k(a, b - h)) / 2 / h)**2)
r0 = 2 * pi * math.log(16 * pi**3 / math.gamma(.25)**4)
ck("-2 pi log |eta(i)|^4", rU(0, 1), r0, 1e-10)
def six(M, sub):                 # 6 slope at U = i: eq. 6.8 (sub) or the invariant coefficient
    f, a, b = gl(lambda X: E3(X) + r0 - (2 * pi * math.log(np.linalg.inv(X)[2, 2]) if sub else 0), M, 1e-3)
    return (a + gU(0., 1., not sub)) / f / f / 6
n = 25.; Mn = np.diag([n**(1 / 3), n**(1 / 3), n**(-2 / 3)])
ck("eq. 6.8 at tau = i, nu = 25, B = 0, U = i: 6 slope", six(Mn, True), 1.030727, 1e-5)
ck("invariant coefficient at the same point: 6 slope", six(Mn, False), 0.758299, 1e-5)
ck("eq. 6.8 in the reduced frame of the same point: 6 slope", six(np.diag([n**(-2 / 3), n**(1 / 3), n**(1 / 3)]), True), 0.676186, 1e-5)
y, T1, T2, th = .5, .2, 1.1, np.array([.3, -.4]); a1 = y**(2 / 3); MT = np.array([[1, T1], [T1, T1 * T1 + T2 * T2]]) / T2
M = np.zeros((3, 3)); M[0, 0] = a1; M[0, 1:] = M[1:, 0] = a1 * th; M[1:, 1:] = a1 * np.outer(th, th) + MT / math.sqrt(a1)
f, a, b = gl(lambda X: E3(X) - 2 * pi * math.log(X[0, 0] * X[1, 1] - X[0, 1]**2), M, 1e-3)
ck("generic point with all axions: value", f + rU(.1, 1.2), 19.956166, 1e-5); ck("generic point: |grad F|^2", a + gU(.1, 1.2, False), 365.0663, 1e-3)

print("D = 7")
ck("Z^4, s = 1 (continued): -8 log 2", E4(np.eye(4)), -8 * math.log(2), 1e-9)
ck("F_7 at the cubic point", E5(np.eye(5)), -8.4574198, 1e-6)
D = lambda y: np.diag([y**.8] + [y**-.2] * 4)
f, a, b = gl(E5, D(.3), 3e-3); ck("Laplacian of F_7 divided by F_7: -24/5", b / f, -4.8, 2e-3)
f, a, b = gl(E4, np.diag([.7, .9, 1.3, 1 / (.7 * .9 * 1.3)]), 3e-3); ck("Laplacian of the one-loop function divided by it, d = 3: -3", b / f, -3, 1e-3)
f, a, b = gl(E5, D(.1), 1e-3); ck("square three-torus, y = 0.1: 5 slope", a / f / f / 36 * 5, 2.936499, 1e-4)

print("The replacement")
f, a, b = gl(lambda X: ep(X, 4.5, V5) + ep(np.linalg.inv(X), 3., V5), np.diag([.7, .9, 1.1, 1.2, 1 / (.7 * .9 * 1.1 * 1.2)]), 1e-3)
ck("D = 7, p = 3, at M = diag(0.7, 0.9, 1.1, 1.2, .): 5 slope", 5 * a / f / f / 324, 0.04202257, 1e-6)
f, a, b = gl(lambda X: ep(X, 3., V3) + 6.026812, Mn, 1e-3)
ck("D = 8, p = 2, at tau = i, nu = 25, B = 0, U = i: 6 slope", 6 * a / f / f / 144, 0.98826516, 1e-5)

print("One-loop function R_d = 2 pi int Gamma_{d,d}, continued")
x, wx = nodes(-.5, .5); lo = np.sqrt(1 - x * x); X = []; W = []
for a0, b0 in ((0, .8), (.8, 3.), (3., 9.), (9., 30.), (30., 90.)):
    u, wu = nodes(a0, b0); X.append((np.repeat(x, 40), (lo[:, None] + u[None]).ravel())); W.append(np.outer(wx, wu).ravel())
t1 = np.concatenate([p[0] for p in X]); t2 = np.concatenate([p[1] for p in X]); ww = np.concatenate(W)
def g(r, t1, t2):    # Gamma_{1,1} at radius r (self-dual radius 1)
    s = 0 * t1
    for m in range(-14, 15):
        for k in range(-5, 6):
            if m * m / r**2 + k * k * r * r < 27: s = s + np.exp(-pi * t2 * (m * m / r**2 + k * k * r * r)) * np.cos(2 * pi * t1 * m * k)
    return np.sqrt(t2) * s
z = -1 / (.31 + .62j); ck("modular invariance of Gamma_{1,1}, r = 1.3: difference", (g(1.3, np.array([.31]), np.array([.62])) - g(1.3, np.array([z.real]), np.array([z.imag])))[0], 0, 1e-12)
cut = lambda d: -(2 / (d - 2)) * (wx * (1 - x * x)**((d - 2) / 4)).sum()        # what is left of tau_2^(d/2) when the power of the cutoff is dropped
def R(d, *r):
    L = np.prod([g(q, t1, t2) for q in list(r) + [1.] * (d - len(r))], axis=0); return 2 * pi * (((L - t2**(d / 2)) / t2**2 * ww).sum() + cut(d))
ck("d = 3, self-dual point: -16 log 2", R(3), -16 * math.log(2), 1e-6)
print(f"  the same integral without the cutoff term: {R(3) - 2 * pi * cut(3):.4f}")
def th4(k, t1, t2):
    q = 1j * pi * (t1 + 1j * t2); return abs(sum(np.exp(q * (n + .5)**2) if k == 2 else np.exp(q * n * n) * (1 if k == 3 else (-1)**n) for n in range(-6, 7)))
def Rso(d): L = t2**(d / 2) * (th4(2, t1, t2)**(2 * d) + th4(3, t1, t2)**(2 * d) + th4(4, t1, t2)**(2 * d)) / 2; return 2 * pi * (((L - t2**(d / 2)) / t2**2 * ww).sum() + cut(d))
for d, v in ((3, -11.76310), (4, -8 * math.log(2)), (5, -3.44485), (6, -2.33249), (7, -1.58071)): ck(f"d = {d}, SO({2 * d}) point", Rso(d), v, 2e-5)

print("One large circle")
xi = lambda s: pi**(-s / 2) * math.gamma(s / 2) * sum(k**-float(s) for k in range(1, 20000)) + (pi**(-s / 2) * math.gamma(s / 2) * 19999.5**(1 - s) / (s - 1))
for d in (4, 5, 6, 7): r = 2.5; ck(f"d = {d}: R_d at radius 2.5 against r R_(d-1) + 4 pi xi(d-2) r^(d-2)", R(d, r) / (r * R(d - 1) + 4 * pi * xi(d - 2) * r**(d - 2)), 1, 2e-5)
def ratio(d, gs2, r):            # tree + one loop, one radius r, the others self-dual; slope divided by the bound
    th, l = 4 * pi * xi(d - 2) * r**(d - 2), r * R(d - 1); B = gs2 / r * (th + l); Aa = 2 * Z3; dl = ((d - 2) * th + l) / (th + l)
    return ((6 * Aa + (d - 2) * B)**2 + (8 - d) * (B * dl)**2) / 36 / (Aa + B)**2
for d, lim, v10 in ((6, 4 / 3, 1.31189), (7, 25 / 18, 1.38610)):
    print(f"  D = {10 - d}, g_s^2 = 0.1, radius 5, 10, 20, 40: slope/bound " + " ".join(f"{ratio(d, .1, r):.5f}" for r in (5, 10, 20, 40)))
    ck(f"D = {10 - d}: radius 10", ratio(d, .1, 10), v10, 2e-5); ck(f"D = {10 - d}: radius 1000, limit {lim:.6f}", ratio(d, .1, 1000), lim, 1e-5)
ck("D = 5: radius 1000, limit 1", ratio(5, .1, 1000), 1, 1e-4)
print("RESULT NOT PASSED" if bad else "RESULT ALL CHECKS PASSED"); raise SystemExit(bad != 0)
