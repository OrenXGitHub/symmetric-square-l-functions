\\ Exact diagonal slope on the eight dimension-one Eisenstein components.
default(parisizemax, 2*10^9);
ap_mod_p2(k,p)=
{
  my(N=p+1, M=p^2, j=k-12);
  \\ The Jacobi series is prod(1-q^n)^3.
  my(J=vector(N));
  for(m=0,N,my(e=m*(m+1)/2); if(e>=N,break); J[e+1]=(-1)^m*(2*m+1));
  my(Jp=Mod(Pol(Vecrev(J)),M));
  my(tr(P)=Mod(Pol(Vecrev(Vecrev(Vec(lift(P)))[1..min(N,poldegree(lift(P))+1)])),M));
  my(P2=tr(Jp^2),P4=tr(P2^2),D=tr(P4^2),E=Mod(1,M));
  if(j, my(c=-2*j/bernfrac(j));
    E=Mod(Pol(Vecrev(vector(N,n,if(n==1,1,c*sigma(n-1,j-1))))),M));
  my(Dv=Vecrev(lift(D)),Ev=Vecrev(lift(E)));
  Dv=concat(Dv,vector(N-#Dv)); Ev=concat(Ev,vector(N-#Ev));
  Mod(sum(i=0,p-1,Dv[i+1]*Ev[p-i]),M);
};
beta(p,m)={
  my(S=lift(sum(a=1,p-1,Mod(a,p^3)^m)));
  if(S%p^2,error("Expected B_m/m divisible by p"));
  Mod(S/p^2,p)/m;
};
cohen_fundamental(r,D)={
  my(c=abs(D), B=bernpol(r,'z));
  -c^(r-1)/r * sum(j=1,c,kronecker(D,j)*subst(B,'z,j/c));
};
check_diagonal(p,k)={
  my(a=ap_mod_p2(k,p));
  if(lift(a)%p!=1,error("Not an ordinary Eisenstein coefficient"));
  my(eta=Mod(lift(a-1)/p,p),b=beta(p,k),d=beta(p,k+p-1)-b,
     normalized_plus=eta/(2*b),slope=normalized_plus*d);
  if(!slope,error("Expected a unit slope"));
  my(r=k-1,h0=-bernfrac(2*r)/(2*r),lambda=2*h0/(-bernfrac(k)/k));
  my(cf=cohen_fundamental(r,-4)+2*cohen_fundamental(r,-3)+2*h0-lambda);
  my(edge=normalized_plus*Mod(-h0,p));
  if(edge!=-eta/4*Mod(p*cf,p),error("Edge kernel and measure disagree"));
  print([p,k,lift(a),lift(b),lift(d),lift(normalized_plus),lift(slope),lift(edge)]);
};
{foreach([[691,12],[3617,16],[43867,18],[283,20],[617,20],[131,22],[593,22],[657931,26]],r,
  check_diagonal(r[1],r[2]));}
quit;

