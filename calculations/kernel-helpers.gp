\\ Fourier coefficients for the triangular basis and Cohen polynomials.

q_basis(p,k,L,prec) = {
  my(q='q, R=Mod(1,p^prec), d=k\12-(k%12==2), b=(k%4==2), a=(k-6*b)\4);
  my(E4=R*(1+240*q*Ser(vector(L,j,sigma(j,3)),q)+O(q^(L+1))));
  my(E6=R*(1-504*q*Ser(vector(L,j,sigma(j,5)),q)+O(q^(L+1))));
  my(A=E4^a*E6^b, Q=(1-E6^2/E4^3)/1728, cols=vector(d));
  for(i=1,d,A*=Q; cols[i]=vector(L,n,polcoef(A,n)));
  cols
}

gegenbauer_coefficient(r,n,t,a) = {
  sum(j=0,n\2,(-a)^j*t^(n-2*j)*binomial(r+n-j-1,n-j)*binomial(n-j,j))
}
