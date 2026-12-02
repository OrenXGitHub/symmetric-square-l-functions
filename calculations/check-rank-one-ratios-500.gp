\\ Q_f(s)/Q_f(k) at every interior even s for Eisenstein components of cuspidal rank one.
\\ The symmetric-square value comes from the Cohen kernel, the period ratio from plus
\\ Manin symbols, both projected to the Eisenstein eigenline of T_2; nothing p-adic in the
\\ sense of measures is used.  For each pair (p,k) the script reports the number of
\\ arguments satisfying the hypotheses of Theorem A and checks that each gives -2 mod p.
\\ This copy treats the nineteen irregular pairs with 300 < p < 500 (about 30 minutes).
\\ gp -q -f -s 6G check-rank-one-ratios-500.gp < /dev/null
read("kernel-helpers.gp");

cohen_exact(k,r,L)={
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

\\ integral triangular basis Delta^j G4^a G6^b over Q, coefficients 1..L
q_basis_Q(k,L)={
  my(q='q, d=k\12-(k%12==2), b=(k%4==2), a=(k-6*b)\4);
  my(E4=1+240*q*Ser(vector(L,j,sigma(j,3)),q)+O(q^(L+1)));
  my(E6=1-504*q*Ser(vector(L,j,sigma(j,5)),q)+O(q^(L+1)));
  my(A=E4^a*E6^b, Q=(1-E6^2/E4^3)/1728, cols=vector(d));
  for(i=1,d,A*=Q; cols[i]=vector(L,n,polcoef(A,n)));
  cols
};

eigen_projector(T,p,target,prec)={
  my(x='x,P=charpoly(T,x),r=select(t->lift(t+O(p))%p==target,polrootspadic(P,p,prec)));
  if(#r!=1,return(0));
  my(F=divrem(P,x-r[1])[1]);
  [subst(F,x,T)/subst(F,x,r[1]), r[1]]
};

rank_one_ratios(p,k)={
  my(d=k\12-(k%12==2),L=2*d+6,prec=30,x='x,target=lift(Mod(1+2^(k-1),p)));
  my(Q=q_basis_Q(k,L),C=matrix(d,d,i,j,Q[j][i]),T=C^-1*matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)));
  \\ cuspidal rank one: the Eisenstein residue is a simple root of the characteristic polynomial mod p
  my(Pbar=Mod(charpoly(T,x),p),m=0,PP=Pbar);
  while(polcoef(PP,0)==0 || subst(PP,x,Mod(target,p))==0, if(subst(PP,x,Mod(target,p))!=0,break); PP=PP/(x-target); m++);
  if(m!=1,return([p,k,"rank",m]));
  my(EP=eigen_projector(T,p,target,prec));
  if(EP==0,return([p,k,"no simple Eisenstein root"]));
  my(E=EP[1], M=msinit(1,k,1), S=mscuspidal(M), U=mshecke(M,2,S), ES=eigen_projector(U,p,target,prec));
  if(ES==0,error("symbol side"));
  ES=ES[1];
  my(j0=0); for(j=1,#ES,if(vecmax(vector(#ES,i,valuation(ES[i,j],p)<prec))&&ES[,j]!=0*ES[,j],j0=j;break));
  my(period=mseval(M,S[1]*ES[,j0],[0,oo]), r0=polcoef(period,k-2));
  if(valuation(r0,p)>=prec-5,error("boundary period vanishes"));
  my(vB=valuation(bernfrac(k)/k,p));
  my(ab=select(a->valuation(bernfrac(a),p)==0 && valuation(bernfrac(k-a),p)==0,vector(k\2-3,i,2*i+2)));
  if(#ab==0,return([p,k,"no endpoint pair"]));
  my(adm=0,good=0,exc=List());
  forstep(s=k+2,2*k-4,2,
    my(t=s-k+1,j=t-1,K=cohen_exact(k,t,L),b=C^-1*K[1..d]~);
    for(n=d+1,L,if(sum(i=1,d,Q[i][n]*b[i])!=K[n],error("Kernel reconstruction at ",s)));
    my(cf=(C[1,]*E*b), rj=polcoef(period,k-2-j)/binomial(k-2,j), r0n=r0);
    my(vr=if(valuation(rj,p)>=prec-5,oo,valuation(rj/r0n,p)));
    my(reg=(s%(p-1)!=0 && (s-k)%(p-1)!=0), vBs=valuation(bernfrac(s)/s,p));
    if(vr==oo, listput(exc,[s,"L(f,t)=0"]); next);
    my(R=-cf*((k-1)*s*(2*k-2-s)!*(t-1)!/(2*k!))*(bernfrac(k)/bernfrac(s))*r0n/rj);
    my(ok=reg && vBs==0 && vr==vB);
    if(ok,
      adm++;
      if(valuation(R,p)!=0 || lift(Mod(truncate(R),p))!=p-2,error("Admissible ratio is not -2 at ",[p,k,s]));
      good++,
      listput(exc,[s,if(!reg,"branch",if(vBs,"B_s/s","period")),valuation(R,p),if(valuation(R,p)==0,lift(Mod(truncate(R),p)),"-")]));
  );
  [p,k,"admissible",adm,"residue -2 at",good,"others",Vec(exc)]
};

{
  foreach([[307,88],[311,292],[347,280],[353,186],[353,300],[379,100],[379,174],[389,200],[401,382],[409,126],[421,240],[433,366],[461,196],[463,130],[467,94],[467,194],[491,292],[491,336],[491,338]],pk,
    print(rank_one_ratios(pk[1],pk[2])));
}
