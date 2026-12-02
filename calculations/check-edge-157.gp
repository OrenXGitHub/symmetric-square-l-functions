\\ The edge at p=157 on the two distinct Eisenstein components.
read("kernel-helpers.gp");
edge(p,k,expected_alpha,expected_ratio) = {
  my(d=k\12-(k%12==2), b=(k%4==2), a=(k-6*b)\4, q='q, x='x, L=2*d+6);
  my(G4=1+240*q*Ser(vector(L,n,sigma(n,3)),q), G6=1-504*q*Ser(vector(L,n,sigma(n,5)),q));
  my(R=Mod(1,p), G=R*G4^a*G6^b, S=q_basis(p,k,L,1));
  my(V=concat([vector(L+1,n,polcoef(G,n-1))], vector(d,j,concat([0],S[j]))));
  my(C=matrix(d+1,d+1,i,j,V[j][i]));
  my(T=matrix(d+1,d+1,i,j,my(n=i-1);V[j][2*n+1]+if(n%2==0,2^(k-1)*V[j][n\2+1],0)));
  my(N=C^-1*T-(1+2^(k-1))*matid(d+1), P=charpoly(N,x), Q=P\x^2);
  if(P!=x^2*Q || !polcoef(Q,0),error("Expected a two-dimensional Eisenstein component"));
  my(e=subst(Q*lift(Mod(Q,R*x^2)^(-1)),x,N));
  if(e*e!=e || N^2*e!=0*e,error("Projector check"));
  my(r=k-1, BP=bernpol(r,'z), hh=vector(4*L+1,i,
    my(n=i-1);
    if(n==0,-bernfrac(2*r)/(2*r),
      if((-n)%4!=0 && (-n)%4!=1,0,
        my(D=coredisc(-n), c=abs(D), f=sqrtint(-n/D));
        -c^(r-1)/r*sum(j=1,c,kronecker(D,j)*subst(BP,'z,j/c))*
          sumdiv(f,j,moebius(j)*kronecker(D,j)*j^(r-1)*sigma(f/j,2*r-1))))));
  my(K=vector(L+1,i,my(n=i-1);sum(t=-sqrtint(4*n),sqrtint(4*n),hh[1+4*n-t^2])));
  if(vecmin(vector(d+1,i,valuation(K[i],p)))<0,error("Kernel not integral"));
  my(coef=C^-1*(R*K[1..d+1]~));
  for(n=d+1,L,if(sum(j=1,d+1,V[j][n+1]*coef[j])!=R*K[n+1],error("Coefficient reconstruction")));
  my(alpha=C[2,]*e*coef, lambda=2*(-bernfrac(2*k-2)/(2*k-2))/(-bernfrac(k)/k));
  my(ratio=if(valuation(lambda,p)<0,R*(-1),alpha/Mod(lambda,p)-1));
  print([p,k,valuation(K[1],p),valuation(lambda,p),lift(alpha),lift(ratio)]);
  if(alpha!=expected_alpha || ratio!=expected_ratio,error("Unexpected edge residue"));
};
edge(157,62,92,156);
edge(157,110,134,54);
quit;

