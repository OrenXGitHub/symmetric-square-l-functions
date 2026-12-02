\\ Check the Eisenstein-boundary index and the cusp Hecke eigenvalue in five rows.
\\ For the lattice tests, M is the space of weight-k modular symbols;
\\ evaluating at {infinity}-{0} tests integrality because its SL_2(Z)-translates
\\ generate the degree-zero divisors on the cusps.
default(parisize,128*10^6);
default(parisizemax,2*10^9);
default(nbthreads,1);

inverse_image(A)={
  my(d=denominator(A), H=mathnf((d*A)~));
  if(#H!=#A,error("Evaluation has a kernel"));
  d*(H~)^(-1)
};

index_row(p,k,expected_gap)={
  my(M=msinit(1,k), n=msdim(M), parts=mscuspidal(M,1));
  my(S=parts[1][1], B=parts[2][1]);
  if(#S!=n-1 || #B!=1,error("Expected a one-dimensional boundary"));
  my(ev=matconcat(vector(n,j,vector(k-1,i,polcoef(
    mseval(M,matid(n)[,j],[oo,0]),i-1))~)));
  my(H=inverse_image(ev), E=matconcat([S,B]), coords=E^(-1)*H);
  \\ After quotient by H intersect S, projection along S gives the image
  \\ of H in the one-dimensional boundary coordinate.
  my(projected=gcd(Vec(coords[n,])), boundary=inverse_image(ev*B)[1,1]);
  if(valuation(boundary/projected,p)!=1,error("Boundary index is not p"));
  my(x0=1+2^(k-1));
  \\ The two signs carry the same cuspidal eigenvalues. Use the plus sign
  \\ to test that the Eisenstein eigenvalue is simple.
  my(Mplus=msinit(1,k,1), Splus=mscuspidal(Mplus));
  my(Pplus=charpoly(mshecke(Mplus,2,Splus)), derivative=subst(Pplus','x,x0));
  if(subst(Pplus,'x,x0)%p || derivative%p==0,error("Eisenstein root is not simple"));
  my(gap=lift(Mod(-subst(Pplus,'x,x0)/p,p)/Mod(derivative,p)));
  if(gap!=expected_gap,error("Unexpected first Hecke coefficient"));
  my(eis_T=mshecke(M,2,parts[2]));
  if(eis_T[1,1]!=x0,error("Unexpected boundary Hecke eigenvalue"));
  print([p,k]," boundary index valuation 1; cusp Hecke gap/p = ",gap);
};
{
  foreach([[37,32,2],[59,44,1],[101,68,5],[157,62,66],[157,110,110]], row,
    index_row(row[1],row[2],row[3]));
}
quit;
