default(parisizemax, 8*10^9);
default(parisize, 10^9);
p = 547; k = 486;
qs = [5471];
N = 3*vecmax(qs) + 10;
\\ ---- q-expansions mod p (polynomials in x, truncated at x^N) ----
tr(f) = f % x^N;                                    \\ f is a polynomial with t_INTMOD coefficients
ser2pol(v) = Mod(1,p)*Pol(Vecrev(v), x);
E4 = ser2pol(concat([1], vector(N-1, n, 240*sigma(n,3))));
E6 = ser2pol(concat([1], vector(N-1, n, -504*sigma(n,5))));
D  = tr((E4^3 - E6^2)/1728);
d  = k\12 - (k%12 == 2);
{
  my(t0 = getabstime());
  F = vector(d+1);
  for (i = 0, d,
    my(b = if ((k - 12*i) % 4 == 0, 0, 1), a = (k - 12*i - 6*b)/4, g = Mod(1,p)*x^0);
    F[i+1] = [i, a, b]);
  \\ powers
  Dp = vector(d+1); Dp[1] = Mod(1,p)*x^0; for (i = 1, d, Dp[i+1] = tr(Dp[i]*D));
  amax = vecmax(vector(d+1, i, F[i][2]));
  E4p = vector(amax+1); E4p[1] = Mod(1,p)*x^0; for (j = 1, amax, E4p[j+1] = tr(E4p[j]*E4));
  B = vector(d+1, i, my(f = tr(Dp[i]*E4p[F[i][2]+1])); if (F[i][3], tr(f*E6), f));
  printf("basis of M_%d(F_%d): %d forms to q^%d  [%d s]\n", k, p, d+1, N-1, (getabstime()-t0)\1000);
}
co(f, n) = polcoef(f, n);
\\ Hecke matrices (column convention on coefficient vectors at n = 0..d, basis unitriangular in q^0..q^d)
C0 = matrix(d+1, d+1, n, i, co(B[i], n-1));
heck(l) = {
  my(lk = Mod(l,p)^(k-1), TM);
  TM = matrix(d+1, d+1, n, i, my(m = n-1); if (m == 0, (1+lk)*co(B[i],0), co(B[i], m*l) + if (m % l == 0, lk*co(B[i], m/l), 0)));
  C0^(-1)*TM;                     \\ T B_i = sum_j M[j,i] B_j
}
T2 = heck(2); T3 = heck(3);
lam(l) = 1 + Mod(l,p)^(k-1);
G2 = matker((T2 - lam(2)*matid(d+1))^(d+1)); G3 = matker((T3 - lam(3)*matid(d+1))^(d+1));
Vb = matintersect(G2, G3);
if (#Vb != 3, error("Wrong Eisenstein block dimension"));
e1 = #Vb;
printf("dim of the Eisenstein generalized eigenspace of M_k(F_p) for T_2,T_3: %d (= e+1)\n", e1);
\\ block forms G_j = sum_i Vb[i,j] B_i
G = vector(e1, j, sum(i = 1, d+1, Vb[i,j]*B[i]));
\\ pivots: indices n with the e1 x e1 matrix A[n,j] = a_n(G_j) invertible
{
  my(L = List(), A0);
  for (n = 0, 200, if (#L < e1,
     my(Lt = concat(Vec(L), [n]));
     if (matrank(matrix(#Lt, e1, r, j, co(G[j], Lt[r]))) == #Lt, listput(L, n))));
  piv = Vec(L);
}
A = matrix(e1, e1, r, j, co(G[j], piv[r]));
printf("pivot indices %s\n", piv);
blockT(l) = {
  my(lk = Mod(l,p)^(k-1), TM);
  TM = matrix(e1, e1, r, j, my(m = piv[r]); if (m == 0, (1+lk)*co(G[j],0), co(G[j], m*l) + if (m % l == 0, lk*co(G[j], m/l), 0)));
  A^(-1)*TM;
}
X2 = blockT(2) - lam(2)*matid(e1);
\\ check that tau = T_2 - lambda_2 is a cyclic generator: tau^e1 = 0, tau^(e1-1) != 0
printf("tau nilpotency: tau^%d == 0: %d, tau^%d != 0: %d\n", e1, X2^e1 == 0*X2, e1-1, X2^(e1-1) != 0*X2);
\\ express X_q = T_q - lambda_q as polynomial in tau: solve sum_{j=0}^{e1-1} c_j tau^j = X_q
taupow = vector(e1, j, X2^(j-1));
inpoly(X) = {
  my(Mt = matrix(e1^2, e1, r, j, my(rr = (r-1)\e1 + 1, cc = (r-1)%e1 + 1); taupow[j][rr,cc]), v = vector(e1^2, r, my(rr = (r-1)\e1 + 1, cc = (r-1)%e1 + 1); X[rr,cc])~, s);
  s = matsolve(Mt, v); if (Mt*s != v, error("not in F_p[tau]")); s~;
}
\\ Kummer symbols
kum(q, z, j) = {
  my(e = 0, zz = Mod(z, q), val, w);
  val = prod(c = 1, p-1, (1 - zz^c)^lift(Mod(c,p)^(-j)));
  w = val^((q-1)/p);
  for (t = 0, p-1, if (zz^t == w, return(t)));
  error("not a p-th root of unity");
}
{
  my(q=qs[1],z=lift(znprimroot(q)^((q-1)/p)));
  my(ka=kum(q,z,k),kb=kum(q,z,2-k),ab=Mod(ka*kb,p));
  my(z2=lift(Mod(z,q)^3));
  if(ab!=Mod(kum(q,z2,k)*kum(q,z2,2-k),p),error("Inconsistent Frobenius product"));
  my(cf=inpoly(blockT(q)-lam(q)*matid(e1)));
  if(cf != Mod(1,p)*[0,362,148] || ab!=250,error("Unexpected Hecke or Kummer coordinates"));
  if(X2^3 != 0*X2 || X2^2==0*X2,error("Wrong nilpotence length"));
  my(scale=cf[2]/ab, ratio=1/(10*scale^2));
  if(scale!=229 || ratio!=349,error("Wrong marked normalization"));
  print(["q",q,"ab",lift(ab),"T_q coordinates",lift(cf),"scale",lift(scale),"coefficient ratio",lift(ratio)]);
}
quit;
