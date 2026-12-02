\\ Independent level-one Manin-symbol construction in native PARI/GP.
\\ This script uses the leading polynomial coefficient in PARI's dual
\\ coordinates for the coefficient of Y^(k-2), that is [P]_0 in Section 3.3
\\ of the paper.
\\ A constant sign or period in both Mellin values cancels from the ratio.

checkPole(p, k, s0) = {
  my(M = msinit(1,k,1), C = mscuspidal(M), T2 = mshecke(M,2,C), Tp = mshecke(M,p,C));
  my(precision = 18, char = charpoly(T2), roots = polrootspadic(char,p,precision));
  my(target = lift(Mod(1+2^(k-1),p)));
  my(root = select(a -> lift(a)%p == target, roots)[1]);
  my(x = variable(char), cofactor = divrem(char, x-root)[1]);
  my(projector = subst(cofactor,x,T2), eigenvector = projector[,1], i = 1);
  for(j=2,#eigenvector, if(valuation(eigenvector[j],p) < valuation(eigenvector[i],p), i=j));
  my(ap = (Tp*eigenvector)[i]/eigenvector[i]);
  my(phi = C[1]*eigenvector, alpha = ap, d = k-2);
  if (precision >= k-1, error("Here alpha approximates a_p because k-1 exceeds working precision."));
  my(level = p^2, ppower = p^precision, factor = 0, denominator = 0, m0 = 0, mlift = 0);
  my(numpart, v_measure = oo);
  for(a=1,level-1,
    if(a%p,
      my(top = polcoef(mseval(M,phi,[a/level,oo]),d));
      my(bottom = polcoef(mseval(M,phi,[a/p,oo]),d));
      my(mass = alpha^(-2)*(top - p^(k-2)*alpha^(-1)*bottom));
      v_measure = min(v_measure,valuation(mass,p));
      factor = lift(Mod(a,ppower)^(-k));
      m0 += mass*factor;
      mlift += mass*factor*a^(p-1);
      denominator += mass*lift(Mod(a,ppower)^(s0-k));
    )
  );
  numpart = (m0-mlift)/p;
  print([p,k,s0, valuation(m0/denominator,p),valuation(mlift/denominator,p),
         valuation(numpart/denominator,p), lift(numpart/denominator)%p,
         v_measure, valuation(denominator,p)]);
  print("Derivative ratio check at claimed first admissible s0: ",lift(numpart/denominator)%p);
}
checkPole(37,32,34);
checkPole(59,44,46);
quit;
