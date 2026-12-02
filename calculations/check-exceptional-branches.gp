\\ The three exceptional arguments (p,k,s) = (101,68,80), (157,62,92), (157,62,110)
\\ of Section 9: reduction modulo p of the normalized plus measure M on the branch of s,
\\ to first order in T, from plus Manin symbols at conductor p^2; the Kubota-Leopoldt
\\ factor Z_2 to first order; and the root of L_p(Sym^2 f) on the branch (Theorem 9.2).
\\ gp -q -f -s 600M check-exceptional-branches.gp < /dev/null
read("kernel-helpers.gp");

\\ plus symbol of the Eisenstein-congruent eigenform, normalized so that the coefficient
\\ of x^(k-2) of its value on the path from 0 to oo is 1; reduced modulo p^2
symbol(p,k) = {
  my(M=msinit(1,k,1),C=mscuspidal(M),T2=mshecke(M,2,C),precision=16);
  my(F=charpoly(T2),x=variable(F),x0=Mod(1+2^(k-1),p));
  my(root=select(a->Mod(lift(a),p)==x0,polrootspadic(F,p,precision))[1]);
  my(proj=subst(divrem(F,x-root)[1],x,T2),e=proj[,1],Phi=C[1]*e);
  my(P=mseval(M,Phi,[0,oo]),w=k-2);
  if(!polcoef(P,w),error("Zero boundary period"));
  P/=polcoef(P,w);
  if(vecmin(vector(w+1,j,valuation(polcoef(P,j-1),p)))<0,error("Boundary normalization not integral"));
  P
};

\\ [phi({oo}-{A/Q})]_0 by the continued fraction of A/Q (Manin's trick)
euclid(A,Q,p,P,V,inv,pow,w) = {
  my(n=A,d=Q,out=0,d0=1,d1=0);
  while(d,
    my(t=n\d,d2=(d0+t*d1)%Q,r=n-t*d);
    if(d2%p,out+=pow[d2+1]*V[lift(Mod(d1*inv[d2+1],Q))+1],out+=pow[d1+1]*polcoef(P,w));
    d0=d1;d1=d2;n=d;d=r;
  );
  -out
};

\\ exact Cohen kernel value Lalg(s) = L(Sym^2 f,s)/(pi^(2s-k+1) <f,f>) to precision p^3
lalg(p,k,s) = {
  my(prec=3,d=k\12-(k%12==2),L=2*d,R=Mod(1,p^prec),t=s-k+1);
  my(Q=q_basis(p,k,L,prec),C=matrix(d,d,i,j,Q[j][i]));
  my(T=C^-1*matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)));
  my(x='x,P=lift(charpoly(T,x)),root=lift(Mod(1+2^(k-1),p)),dp=Mod(subst(deriv(P,x),x,root),p));
  for(n=1,prec-1,root+=p^n*lift(Mod(-(subst(P,x,root)/p^n),p)/dp));
  my(g=divrem(R*P,x-root)[1],e=subst(g,x,T)/subst(g,x,root));
  my(Bp=bernpol(t,'z),H=vector(4*L+1,i,my(n=i-1);
    if(n==0,-bernfrac(2*t)/(2*t),if((-n)%4!=0 && (-n)%4!=1,0,
      my(D=coredisc(-n),c=abs(D),f=sqrtint(-n/D));
      -c^(t-1)/t*sum(a=1,c,kronecker(D,a)*subst(Bp,'z,a/c))*
        sumdiv(f,a,moebius(a)*kronecker(D,a)*a^(t-1)*sigma(f/a,2*t-1))))));
  my(K=vector(L,n,sum(u=-sqrtint(4*n),sqrtint(4*n),gegenbauer_coefficient(t,k-t-1,u,n)*H[1+4*n-u^2])));
  my(b=C^-1*(R*K[1..d]~));
  lift(C[1,]*e*b)/(-(s-1)!*(k-2)!/((2*k-2-s)!*2^(2*s-2)))
};

check(p,k,cs,tests) = {
  my(Q=p^2,P0=symbol(p,k),P=Mod(lift(P0),Q),w=k-2,pts=vector(Q,i,Mod(i-1,Q)));
  my(V=vector(Q,i,lift(subst(P,'x,pts[i]))),pow=vector(Q,i,lift(pts[i]^w)),inv=vector(Q,i,if((i-1)%p,lift(pts[i]^-1),0)));
  my(all=concat(cs,tests),num=vector(#all),ct=vector(#all),ref=0,fiber=matrix(#all,p));
  for(A=1,Q-1,
    if(A%p,
      my(m=lift(Mod(euclid(A,Q,p,P,V,inv,pow,w),Q)),fermat=(lift(pts[A+1]^(p-1))-1)/p,om=pts[A+1]^p,ak=pts[A+1]^(-k));
      ref+=m*A^2;
      for(j=1,#all,
        my(wt=lift(om^all[j]*ak));
        num[j]-=m*wt*fermat;ct[j]+=m*wt;fiber[j,lift(Mod(-fermat,p))+1]+=m*wt)));
  if(Mod(fiber,p)!=0*fiber,error("A projected mass is not divisible by p"));
  if(ref%p,error("Nondivisibility at reference"));
  my(r=Mod(ref/p,p),bk=Mod(bernfrac(k)/(k*p),p));
  if(!r,error("Reference moment not unit after scaling"));
  my(vM=r/(2*bk));
  print("Row ",[p,k],": all ",#all*p," projected masses at conductor p^2 are divisible by p; v M(x^(k+2)) = ",lift(vM));
  \\ zeroth moments against the period polynomial (Lemma 7.6 with v R_f = 1)
  for(j=#cs+1,#all,
    my(s=all[j],i=s-k,mi=polcoef(P0,w-i)/binomial(w,i),ratio=(-1)^(i/2)*mi);
    my(direct=Mod((-1)^((k+s)/2)*ratio/p,p)/(2*bk),riemann=Mod(ct[j]/p,p)*vM/r);
    if(direct!=riemann,error("Zeroth moment disagrees with the period polynomial at s=",s));
    print("  test s=",s,": v M(x^s) = ",lift(direct)," from the period polynomial and from the conductor-p^2 sum"));
  for(j=1,#cs,
    my(s=cs[j],n=s%(p-1),M0=Mod(ct[j]/p,p)*vM/r,M1=Mod(num[j]/p,p)*vM/r);
    my(Z0=-Mod(bernfrac(n)/n,p),d=(bernfrac(n+p-1)/(n+p-1)-bernfrac(n)/n)/p);
    if(valuation(d,p)<0,error("Kummer congruence"));
    my(Z1=Mod(d,p),A1=M1*Z0+M0*Z1,t=s-k+1);
    my(La=lalg(p,k,s),vL=valuation(La,p));
    my(As=Mod((t-1)!*(s-1)!/2^(2*s+1),p)*Mod(La/p^vL,p));
    print("  s=",s,": v M(0), v M'(0) = ",lift(M0),", ",lift(M1),";  Z_2(0), Z_2'(0) = ",lift(Z0),", ",lift(Z1),
          ";  A'(0) = ",lift(A1),";  v_p(Lalg(s)) = ",vL,", A(x^s)/p = ",lift(As),
          ";  rho/p = ",if(A1,lift(s-As/A1),"undefined"));
    if(!A1 || vL!=1,error("Expected a simple zero")));
};
check(101,68,[80],[70,72,74,90]);
check(157,62,[92,110],[64,66,68,100]);
quit;
