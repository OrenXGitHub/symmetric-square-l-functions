# dim1_eisenstein_pole.py — Proposition 8.1 and Example 8.2 of the paper (Sections 8.2 and 8.3):
# for dim S_k = 1, every ratio Q_f(s)/Q_f(k) at interior even s is a p-adic unit congruent to -2,
# computed in absolute form via the Eisenstein pole of the f-coefficient functional
# ell_f = a_1 - 2 a_0/zeta(1-k) on M_k. sympy only; exact rational arithmetic.
#
# Ingredients (all classical, all sourced):
#   Zagier 1977, Theorem 2 and (28):   (f, C_{k,r}) = pre(s) * L(Sym^2 f, s) * pi^{...}(f,f),  s = k+r-1
#   Zagier 1977, (77) at nu = 0 (= Rankin 1952; equation (7.1) of the paper):
#        ell_f(E_a E_b) = (-1)^{b/2} (2a/B_a)(2b/B_b) 2^{1-k} L*(k-1) L*(b) / (f,f),   a+b = k
#   Kohnen–Zagier 1984, §1.2, Theorem 1 (equation (8.3) of the paper), valid for 0 < m,n < k-2 of opposite parity:
#        (R_m,R_n) := L*(m+1) L*(n+1)/(f,f)  = Bernoulli expression
#   L*(s) = (2 pi)^{-s} Gamma(s) L(f,s) = (-1)^{k/2} L*(k-s);  Lambda(i) = 2^{i-1} L*(i)/((i-1)! L*(1))
#   ell_f(X) = a_1(X) - 2 a_0(X)/zeta(1-k)  on M_k = Q E_k + Q f  (E_k = 1 + ..., f = q + ...)
from sympy import Rational, Integer, Symbol, Poly, series, bernoulli as bpoly, factorial, binomial, kronecker_symbol, factorint, divisor_sigma, divisors
from sympy.functions.combinatorial.numbers import bernoulli as Bern, mobius
from sympy import primefactors
import math, sys
x = Symbol('x')

def zeta_neg(n):            # zeta(1-n) for even n >= 2
    return -Bern(n)/n
def Z(n):                   # Z(n) = zeta(n)/pi^n, n even
    return (-1)**(n//2+1)*Rational(2**(n-1))*Bern(n)/factorial(n)
def rho(j):                 # Kohnen–Zagier rho
    if j < 0 or j % 2: return Integer(0)
    return (-1)**(j//2+1)*Bern(j)/factorial(j)
def KZ(k, m, n):            # (R_m,R_n) = L*(m+1)L*(n+1)/(f,f), dim S_k = 1, 0<m,n<k-2, opposite parity
    assert 0 < m < k-2 and 0 < n < k-2 and (m+n) % 2 == 1
    mt, nt = k-2-m, k-2-n
    tot = (rho(m-nt+1)*factorial(m)*factorial(n) + rho(nt-m+1)*factorial(mt)*factorial(nt)
           + (-1)**(k//2)*(rho(m-n+1)*factorial(m)*factorial(nt) + rho(n-m+1)*factorial(mt)*factorial(n)))
    return tot*Rational(2**(k-2))/factorial(k-2)
def ell_f_EE(k, a, b):      # ell_f(E_a E_b) = a_1 - 2 a_0/zeta(1-k), a_0 = 1, a_1 = a_1(E_a)+a_1(E_b)
    a1 = -Rational(2*a)/Bern(a) - Rational(2*b)/Bern(b)
    return a1, -2/zeta_neg(k)          # (integral part, polar part)
def R0e(k, e):              # (R_0,R_e) = L*(1)L*(e+1)/(f,f) via Rankin with (a,b) = (k-e-1, e+1)
    b = e+1; a = k-b
    assert a >= 4 and b >= 4 and a % 2 == 0 and b % 2 == 0
    a1, pol = ell_f_EE(k, a, b)
    c = (-1)**(k//2)*(-1)**(b//2)*Bern(a)*Bern(b)*Rational(2**(k-1))/(4*a*b)   # L*(1) = (-1)^{k/2} L*(k-1)
    return c*(a1+pol), c*pol, c          # (full, polar part only, constant c)
# ---- Cohen's kernel, first coefficient (dim 1: ell_f(C_{k,r}) = a_1 for r <= k-3)
def B_gen(r, D):
    m = abs(D); return Integer(m)**(r-1)*sum(kronecker_symbol(D, a)*bpoly(r, Rational(a, m)) for a in range(1, m+1))
def H(r, N):                # Cohen's H(r,N), r odd
    if N == 0: return -Bern(2*r)/(2*r)
    D = -N; f = 1
    for q, e in factorint(N).items():
        while e >= 2 and (D//(q*q)) % 4 in (0, 1): D //= q*q; f *= q; e -= 2
    return (-B_gen(r, D)/r)*sum(mobius(d)*kronecker_symbol(D, d)*d**(r-1)*divisor_sigma(f//d, 2*r-1) for d in divisors(f))
def P(k, r, t, n):
    s = series((1-t*x+n*x**2)**(-r), x, 0, k-r).removeO(); return Poly(s, x).coeff_monomial(x**(k-r-1))
def cohen_coeff(k, r, n):   # n-th coefficient of C_{k,r}
    if n == 0: return H(r, 0) if r == k-1 else Integer(0)   # constant term zeta(3-2k) at the edge, else 0
    T = int(math.isqrt(4*n))
    return sum(P(k, r, t, n)*H(r, 4*n-t*t) for t in range(-T, T+1) if (4*n-t*t) % 4 in (0, 3))
def pre(k, s): return -Rational(factorial(s-1)*factorial(k-2), factorial(2*k-2-s)*2**(2*s-2))
def Lalg_k(k): return Rational(2**(2*k-1), factorial(k-1))
def vp(q, p):
    q = Rational(q);
    if q == 0: return 99
    v = 0; n, d = q.p, q.q
    while n % p == 0: n //= p; v += 1
    while d % p == 0: d //= p; v -= 1
    return v
def unit_mod(q, p):         # unit part of q (after removing p^{v}) mod p
    q = Rational(q); v = vp(q, p); n, d = q.p, q.q
    while n % p == 0: n //= p
    while d % p == 0: d //= p
    return (n*pow(d, -1, p)) % p

def run(k, verbose=True):
    ps = [p for p in primefactors((Bern(k)/k).p)]   # Eisenstein primes; for these weights all exceed 2k, so every constant below is p-integral
    print(f"\n===== k = {k}, dim S_k = 1, Eisenstein primes {ps} =====")
    # 1. Zagier's printed C_{12,r} as a check of the kernel code
    if k == 12:
        print("a_1(C_12,r) for r=3,5,7,9:", [cohen_coeff(12, r, 1) for r in (3, 5, 7, 9)],
              "  (Zagier 1977 p. 116 prints -180/7, -210, -1120, -20736; the last appears to have lost the factor 1/7, see Section 8.2 of the paper: a_1(C_12,9) = -20736/7)")
    # 2. consistency of the Eisenstein-pole Rankin values across e (checks (77) at nu=0 against KZ)
    es = [e for e in range(3, k-4, 2) if k-e-1 >= 4]
    lam = {}
    for i in range(3, k-2, 2):           # Lambda(i), i odd interior: L*(i)/L*(1) = (R_{i-1},R_e)/(R_0,R_e)
        vals = []
        for e in es:
            if (i-1) == 0 or (i-1) >= k-2: continue
            full, pol, c = R0e(k, e)
            vals.append(KZ(k, i-1, e)/full)
        assert all(v == vals[0] for v in vals), ("inconsistent", i, vals)
        lam[i] = Rational(2**(i-1))/factorial(i-1)*vals[0]
    if k == 12:
        print("Lambda(i), i=3..9:", [lam[i] for i in (3, 5, 7, 9)])
        print("  Manin check: r_2/r_0 = -L*(3)/L*(1) =", -lam[3]*factorial(2)/2**2, " (expect -691/1620);",
              " r_4/r_0 = L*(5)/L*(1) =", lam[5]*factorial(4)/2**4, "(expect 691/2520)")
    # 3. the absolute congruence at every interior s, every Eisenstein prime
    e = es[0]; full, pol, c = R0e(k, e); b = e+1; a = k-b
    print(f"Rankin (R_0,R_{e}) = L*(1)L*({e+1})/(f,f) = {full};  polar part -2c/zeta(1-k) = {pol};  integral part = {full-pol}")
    # the Kohnen–Zagier formula formally evaluated at m = 0 (outside its range) gives exactly the integral part
    def KZ_formal(k, m, n):
        mt, nt = k-2-m, k-2-n
        tot = (rho(m-nt+1)*factorial(m)*factorial(n) + rho(nt-m+1)*factorial(mt)*factorial(nt)
               + (-1)**(k//2)*(rho(m-n+1)*factorial(m)*factorial(nt) + rho(n-m+1)*factorial(mt)*factorial(n)))
        return tot*Rational(2**(k-2))/factorial(k-2)
    print("KZ formula formally at m=0 equals the integral part of (R_0,R_e) for all e:",
          all(KZ_formal(k, 0, ee) == R0e(k, ee)[0]-R0e(k, ee)[1] for ee in es))
    print(" s   i=s-k+1   v_p: L^alg | Z(s)/Z(k) | Lam |  LHS/RHS (−2) | LHS/RHS using polar part only | with +2 instead")
    for s in range(k+2, 2*k-3, 2):
        i = s-k+1; r = i
        Lalg = cohen_coeff(k, r, 1)/pre(k, s)
        RHS = -2*Lalg_k(k)*Z(s)/Z(k)*lam[i]
        # polar-part version: Lambda with (R_0,R_e) replaced by its polar part
        lam_pol = Rational(2**(i-1))/factorial(i-1)*KZ(k, i-1, e)/pol
        RHS_pol = -2*Lalg_k(k)*Z(s)/Z(k)*lam_pol
        # Bernoulli form:  (-1)^{b/2} 8ab/(B_a B_b) * 2^{s-k} Z(s)/(s-k)! * (R_{s-k},R_e)
        RHS_bern = (-1)**(b//2)*Rational(8*a*b)/(Bern(a)*Bern(b))*Rational(2**(s-k))*Z(s)/factorial(s-k)*KZ(k, s-k, e)
        assert RHS_pol == RHS_bern
        # the Bernoulli-form congruence for EVERY admissible e (not only e = es[0])
        for ee in es:
            bb = ee+1; aa = k-bb
            rb = (-1)**(bb//2)*Rational(8*aa*bb)/(Bern(aa)*Bern(bb))*Rational(2**(s-k))*Z(s)/factorial(s-k)*KZ(k, s-k, ee)
            for p in ps:
                if lam[i] != 0:
                    assert vp(Lalg, p) == vp(rb, p) and unit_mod(Lalg/rb, p) == 1, ("Bernoulli form fails", k, s, ee, p)
        if k == 12: print(f"   k=12, s={s}: L^alg(Sym^2 Delta,s) = {Lalg},  RHS(-2) = {RHS},  Lambda({i}) = {lam[i]}")
        row = f"{s:3d}  {i:3d}      "
        for p in ps:
            vL, vZ, vl = vp(Lalg, p), vp(Z(s)/Z(k), p), vp(lam[i], p)
            ok = (vL == vp(RHS, p))
            q1 = unit_mod(Lalg/RHS, p) if ok else None
            q2 = unit_mod(Lalg/RHS_pol, p) if vp(RHS_pol, p) == vL else None
            q3 = unit_mod(-Lalg/RHS, p) if ok else None
            row += f" p={p}: {vL:2d} | {vZ:2d} | {vl:2d} |  {q1} | {q2} | {q3}   "
        print(row)
    # 4. the edge s = 2k-2: C_{k,k-1} is not cuspidal; ell_f = a_1 - 2 a_0/zeta(1-k) with a_0 = zeta(3-2k)
    s = 2*k-2; r = k-1
    a0 = cohen_coeff(k, r, 0); a1 = cohen_coeff(k, r, 1)
    lam_k = 2*a0/zeta_neg(k)                   # lambda_k = 2 zeta(3-2k)/zeta(1-k), equation (8.2) of the paper
    cf = a1 - lam_k                            # f-coefficient of C_k
    Lalg_edge = cf/pre(k, s)
    RHS_edge = -2*Lalg_k(k)*Z(s)/Z(k)*Rational(2**(k-2))/factorial(k-2)*(-1)**(k//2)*Rational(1)  # Lambda(k-1) = 2^{k-2} L*(k-1)/((k-2)! L*(1)) = (-1)^{k/2} 2^{k-2}/(k-2)!
    print(f"edge s={s}: a_0(C_k)=zeta(3-2k)={a0}, lambda_k={lam_k}, a_1(C_k)={a1}, c_f={cf}")
    for p in ps:
        print(f"   p={p}: v(c_f)={vp(cf,p)}, v(lambda_k)={vp(lam_k,p)}, v(B_(2k-2))={vp(Bern(2*k-2),p)},"
              f"  c_f/lambda_k mod p = {unit_mod(cf/lam_k,p) if vp(cf,p)==vp(lam_k,p) else 'val differ'},"
              f"  L^alg(2k-2)/RHS(-2) mod p = {unit_mod(Lalg_edge/RHS_edge,p) if vp(Lalg_edge,p)==vp(RHS_edge,p) else 'val differ'}"
              f"  (expect 1/2 = {pow(2,-1,p)}: at the edge s = 2k-2 the congruence is -1, not -2; Proposition 8.3 of the paper)")
    return lam

if __name__ == "__main__":
    ks = [int(a) for a in sys.argv[1:]] or [12, 16, 18, 20, 22, 26]
    for k in ks: run(k)
