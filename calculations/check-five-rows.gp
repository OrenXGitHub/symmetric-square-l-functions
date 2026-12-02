\\ Lalg(s) = L(Sym^2 f,s)/(pi^(2s-k+1) <f,f>) modulo p^3 at the 73 arguments of
\\ Theorem 9.2(i): even s with k+2 <= s <= min(2k-4,p-3), for the five pairs
\\ (37,32), (59,44), (101,68), (157,62), (157,110).  Exact Cohen kernels, projected by the
\\ spectral idempotent of T_2 on an integral triangular q-expansion basis.
\\ gp -q -f -s 600M check-five-rows.gp < /dev/null

q_basis(p,k,L,prec) = {
  my(q='q, R=Mod(1,p^prec), d=k\12-(k%12==2), b=(k%4==2), a=(k-6*b)\4);
  my(E4=R*(1+240*q*Ser(vector(L,j,sigma(j,3)),q)+O(q^(L+1))));
  my(E6=R*(1-504*q*Ser(vector(L,j,sigma(j,5)),q)+O(q^(L+1))));
  my(A=E4^a*E6^b, Q=(1-E6^2/E4^3)/1728, cols=vector(d));
  for(i=1,d,A*=Q; cols[i]=vector(L,n,polcoef(A,n)));
  cols
}

projector(k,p,prec) = {
  my(d=k\12-(k%12==2), Q=q_basis(p,k,2*d,prec), C=matrix(d,d,i,j,Q[j][i]));
  my(B=matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)), T=C^-1*B);
  my(x='x, P=lift(charpoly(T,x)), root=lift(Mod(1+2^(k-1),p)), dp=Mod(subst(deriv(P,x),x,root),p));
  if(!dp,error("Expected a simple residual Eisenstein eigenvalue"));
  for(n=1,prec-1,
    my(delta=lift(Mod(-(subst(P,x,root)/p^n),p)/dp));
    root+=p^n*delta);
  my(R=Mod(1,p^prec), factors=divrem(R*P,x-root));
  if(factors[2],error("Hensel root failed"));
  my(g=factors[1], e=subst(g,x,T)/subst(g,x,root));
  if(e*e!=e || e*T!=root*e,error("Spectral projector failed"));
  [Q, C^-1, C[1,]*e]
}

gegenbauer_coefficient(r,n,t,a) = {
  sum(j=0,n\2,(-a)^j*t^(n-2*j)*binomial(r+n-j-1,n-j)*binomial(n-j,j))
}

cohen_number(r,n,B) = {
  if(n==0,return(-bernfrac(2*r)/(2*r)));
  my(d0=-n);
  if(d0%4!=0 && d0%4!=1,return(0));
  my(D=coredisc(d0), P=abs(D), f=sqrtint(d0/D), chi_b=0);
  for(a=1,P,chi_b+=kronecker(D,a)*subst(B,'u,a/P));
  -P^(r-1)*chi_b/r*sumdiv(f,b,moebius(b)*kronecker(D,b)*b^(r-1)*sigma(f/b,2*r-1))
}

kernel(k,r,N) = {
  my(B=bernpol(r,'u), coeff=vector(N), h=vector(4*N+1,i,cohen_number(r,i-1,B)));
  for(n=1,N,coeff[n]=sum(t=-sqrtint(4*n),sqrtint(4*n),gegenbauer_coefficient(r,k-r-1,t,n)*h[4*n-t^2+1]));
  coeff
}

check_row(p,k,tmax) = {
  my(prec=3,R=Mod(1,p^prec),S=projector(k,p,prec), Q=S[1], m=#Q, v);
  my(out=List());
  forstep(t=3,tmax,2,
    my(s=k-1+t, C=kernel(k,t,2*m)*R);
    my(cuspidal_coeff=S[2]*C[1..m]~);
    for(n=m+1,2*m,
      if(sum(i=1,m,Q[i][n]*cuspidal_coeff[i])!=C[n],error("Kernel q-expansion check")));
    my(A=S[3]*cuspidal_coeff/(-(s-1)!*(k-2)!/((2*k-2-s)!*2^(2*s-2))));
    v=valuation(lift(A),p);
    if(v!=0,listput(out,[s,v,lift(Mod(lift(A)/p^v,p^2))]));
    if(t==3,print("p=",p," k=",k," Lalg(k+2) mod p^2 = ",lift(Mod(lift(A),p^2))));
  );
  print("p=",p," k=",k," points=", (tmax-1)/2, " and non-unit [s,v,unit mod p^2]: ",Vec(out));
};

foreach([[37,32,3],[59,44,13],[101,68,31],[157,62,59],[157,110,45]], r,check_row(r[1],r[2],r[3]));
quit;
