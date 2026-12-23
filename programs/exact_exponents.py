"""Exact rational arithmetic (standard library only): exponents, Laplace eigenvalues and domains of convergence, D = 3,...,8.

E_n, n = 11 - D, with the numbering of Bourbaki (chain 1-3-4-...-n, node 2 attached to node 4). Node 1: string perturbation theory.
Node 2: large M-theory torus. Node n: one large circle. In the metric R - |d phi|^2 an Eisenstein series with terms
exp(2 s <Lambda, H>) has |grad log term|^2 = 4 s^2 <Lambda, Lambda>, eigenvalue 4 s^2 <Lambda, Lambda> - 4 s <Lambda, rho>,
and converges absolutely exactly for s > <Lambda, rho>/<Lambda, Lambda>."""
from fractions import Fraction as Q
from math import isqrt, comb
bad = 0
def ck(name, a, b):
    global bad
    ok = a == b
    bad += not ok
    print(f"  {name:58s} {str(a):>8s} {'ok' if ok else 'FAILED, expected ' + str(b)}")
def inverse(A):
    n = len(A); M = [[Q(x) for x in r] + [Q(i == j) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for i in range(n):
            if i != c: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]
def sqrtq(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator); assert a * a == q.numerator and b * b == q.denominator; return Q(a, b)
lam = lambda D: Q(6 * (11 - D) * (D - 8), D - 2)          # eigenvalue of F_D in this metric (twice that of 1004.0163, eq. 1.4)
for D in range(8, 2, -1):
    n = 11 - D
    edges = [(1, 3), (3, 4), (2, 4)] + [(i, i + 1) for i in range(4, 8)]
    A = [[2 if i == j else -int((i, j) in edges or (j, i) in edges) for j in range(1, n + 1)] for i in range(1, n + 1)]
    W = inverse(A); norm = lambda i: W[i - 1][i - 1]; rho = lambda i: sum(W[i - 1])
    print(f"D = {D}")
    ck("string node, s=3/2: |grad log term|^2 (D-2)/36", 9 * norm(1) * (D - 2) / 36, Q(1))
    ck("string node, s=3/2: eigenvalue", 9 * norm(1) - 6 * rho(1), lam(D))
    ck("M-theory node, s=p: |grad log term|^2 (D-2)/(36 p^2)", 4 * norm(2) * (D - 2) / 36, Q(11 - D, 9))
    p1, p2 = rho(1) / norm(1) * Q(2, 3), rho(2) / norm(2)
    ck("first sum converges for p >", p1, 1 + Q((11 - D) * (8 - D), 6))
    ck("second sum converges for p >", p2, 1 + Q(3 * (8 - D), 2))
    N = 3 * comb(n, 3) + 6 * comb(n, 6) + (72 if n == 8 else 0)   # C_3, C_6 and dual graviton shifts
    ck("the same from the scaling of the shifts", Q((D - 2) * N, 6 * n), p2)
    if D < 8:
        k = Q(D - 2, D - 1); c = sqrtq(k / norm(n)); drift = 2 * c * rho(n)      # x^a: eigenvalue k a^2 - drift a
        a, b = Q((8 - D) * (D - 1), D - 2), Q(6, D - 2)
        ck("circle: eigenvalue of x^p2", k * a * a - drift * a, lam(D))
        ck("circle: eigenvalue of x^p1 F_(D+1)", k * b * b - drift * b + lam(D + 1), lam(D))
        ck("circle: p2 - p1", a - b, Q(7 - D))
        if D < 7: ck("circle: limit of slope / bound", k * a * a * Q(D - 2, 36), {6: Q(5, 9), 5: Q(1), 4: Q(4, 3), 3: Q(25, 18)}[D])
        d = 10 - D; beta = Q(6 + (11 - D) * (8 - D)); e = Q(-6, D - 2)           # y^a: eigenvalue (D-2) a^2 + beta a
        ck("weak coupling: eigenvalue of y^(-6/(D-2))", (D - 2) * e * e + beta * e, lam(D))
        ck("weak coupling: eigenvalue of the one-loop function", lam(D) - (D - 2) * (e + 1) ** 2 - beta * (e + 1), Q(-d * (d - 2)))
        print(f"  supergravity loops of order s^0: {Q(6, D - 2)} {'(an integer: constant not fixed by powers)' if Q(6, D - 2).denominator == 1 else '(not an integer)'}")
k, drift = Q(2, 3), 18                                    # D = 4, one large circle
if k * 49 - drift * 7 == lam(4): bad += 1; print("  FAILED: the control x^7 passed")
else: print("Control: in D = 4 the wrong power x^7 in place of x^6 does not solve the Laplace equation   ok")
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT NOT PASSED"); raise SystemExit(bad != 0)
