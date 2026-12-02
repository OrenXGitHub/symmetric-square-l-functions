\\ A cancelled and a retained Kubota-Leopoldt zero at (157,62).
read("kernel-helpers.gp");

cohen_coefficients(k,r,L)={
  my(B=bernpol(r,'z), H=vector(4*L+1,i,
    my(n=i-1);
    if(n==0,-bernfrac(2*r)/(2*r),
      if((-n)%4!=0 && (-n)%4!=1,0,
        my(D=coredisc(-n), c=abs(D), f=sqrtint(-n/D));
        -c^(r-1)/r*sum(a=1,c,kronecker(D,a)*subst(B,'z,a/c))*
          sumdiv(f,a,moebius(a)*kronecker(D,a)*a^(r-1)*sigma(f/a,2*r-1))))));
  vector(L,n,sum(t=-sqrtint(4*n),sqrtint(4*n),
    gegenbauer_coefficient(r,k-r-1,t,n)*H[1+4*n-t^2]));
};

isolate(T,p,target,prec)={
  my(x='x,P=charpoly(T,x),r=select(t->lift(t)%p==target,polrootspadic(P,p,prec)));
  if(#r!=1,error("Expected one Eisenstein root"));
  my(F=divrem(P,x-r[1])[1]);
  subst(F,x,T)/subst(F,x,r[1]);
};

regular_checks() = {
  my(p=157,k=62,d=4,L=2*d,prec=8,R=Mod(1,p^prec),target=lift(Mod(1+2^(k-1),p)));
  my(Q=q_basis(p,k,L,prec),C=matrix(d,d,i,j,Q[j][i]),T=C^-1*matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)));
  my(E=isolate(lift(T),p,target,prec), M=msinit(1,k,1),S=mscuspidal(M),U=mshecke(M,2,S));
  my(ES=isolate(U,p,target,prec),j0=0);
  for(j=1,#ES,if(vecmax(vector(#ES,i,valuation(ES[i,j],p)<prec)),j0=j;break));
  if(!j0,error("No eigenvector"));
  my(period=mseval(M,S[1]*ES[,j0],[0,oo]),r0=polcoef(period,k-2));
  if(!r0,error("Boundary period zero"));
  foreach([92,108,110],s,
    my(t=s-k+1,j=t-1,K=cohen_coefficients(k,t,L),b=C^-1*(R*K[1..d]~));
    for(n=d+1,L,if(sum(i=1,d,Q[i][n]*b[i])!=R*K[n],error("Kernel reconstruction")));
    my(cf=C[1,]*R*E*b, W=-lift(cf)/(8*binomial(k-2,j))*(1+O(p^prec)),w=valuation(W,p));
    my(Z1=-Mod(bernfrac((k-s)%(p-1))/((k-s)%(p-1)),p),Z2=-Mod(bernfrac(s)/s,p));
    my(rj=polcoef(period,k-2-j)/binomial(k-2,j));
    my(res="undefined");
    if(s!=92,
      my(Rs=-lift(cf)*((k-1)*s*(2*k-2-s)!*(t-1)!/(2*k!))*
        (bernfrac(k)/bernfrac(s))*r0/rj);
      if(valuation(Rs,p)!=0,error("Expected a unit classical ratio"));
      res=lift(Mod(lift(Rs),p));
    );
    my(out=[s,lift(Z1),lift(Z2),w,lift(Mod(lift(W/p^w),p)),res]);
    print(out);
    if(s==108 && (Z1 || !Z2 || w || res!=155),error("Cancelled branch check"));
    if(s==110 && (!Z1 || Z2 || w!=1 || res!=33),error("Retained branch check"));
  );
};
regular_checks();
quit;

