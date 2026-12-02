\\ Computation 9.3: for every irregular pair (p,k) with p < 500 (all of cuspidal rank one),
\\ the arguments s with k+2 <= s <= min(2k-4,p-3) at which Lalg(s) is not a p-adic unit,
\\ and for each of them the first-order data of M and Z_2 on the branch of s and the
\\ root of L_p(Sym^2 f), computed as in check-exceptional-branches.gp.
\\ gp -q -f -s 4G check-exceptional-all.gp < /dev/null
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


row(p,k) = {
  my(smax=min(2*k-4,p-3),win=List(),exc=List());
  forstep(s=k+2,smax,2,listput(win,s));
  win=Vec(win);
  if(#win==0,print([p,k,"arguments",0,"exceptional",[]]);return(0));
  my(La=vector(#win,i,lalg(p,k,win[i])));
  for(i=1,#win,if(valuation(La[i],p)<0,error("Lalg not integral")); if(valuation(La[i],p)>0,listput(exc,i)));
  exc=Vec(exc);
  if(#exc==0,print([p,k,"arguments",#win,"exceptional",[]]);return(#win));
  my(tests=vector(min(6,#win),i,win[1+((i-1)*(#win-1))\max(1,min(6,#win)-1)]));
  tests=Set(tests);
  my(Q=p^2,P0=symbol(p,k),P=Mod(lift(P0),Q),w=k-2,pts=vector(Q,i,Mod(i-1,Q)));
  my(V=vector(Q,i,lift(subst(P,'x,pts[i]))),pow=vector(Q,i,lift(pts[i]^w)),inv=vector(Q,i,if((i-1)%p,lift(pts[i]^-1),0)));
  my(all=concat(vector(#exc,i,win[exc[i]]),tests),num=vector(#all),ct=vector(#all),fiber=matrix(#all,p));
  for(A=1,Q-1,
    if(A%p,
      my(m=lift(Mod(euclid(A,Q,p,P,V,inv,pow,w),Q)),fermat=(lift(pts[A+1]^(p-1))-1)/p,om=pts[A+1]^p,ak=pts[A+1]^(-k));
      for(j=1,#all,
        my(wt=lift(om^all[j]*ak));
        num[j]-=m*wt*fermat;ct[j]+=m*wt;fiber[j,lift(Mod(-fermat,p))+1]+=m*wt)));
  if(Mod(fiber,p)!=0*fiber,error("A projected mass is not divisible by p"));
  my(bk=Mod(bernfrac(k)/(k*p),p),direct(s)=my(i=s-k,mi=polcoef(P0,w-i)/binomial(w,i));Mod((-1)^((k+s)/2)*(-1)^(i/2)*mi/p,p)/(2*bk));
  my(c=0,ntest=0);
  for(j=#exc+1,#all,if(Mod(ct[j]/p,p)!=0 && c==0,c=direct(all[j])/Mod(ct[j]/p,p)));
  if(c==0,error("No unit test argument"));
  for(j=#exc+1,#all,if(direct(all[j])!=c*Mod(ct[j]/p,p),error("Zeroth moment disagrees at s=",all[j]));ntest++);
  my(out=List());
  for(j=1,#exc,
    my(s=all[j],n=s%(p-1),M0=c*Mod(ct[j]/p,p),M1=c*Mod(num[j]/p,p));
    if(M0!=direct(s),error("Zeroth moment disagrees at the exceptional argument"));
    my(Z0=-Mod(bernfrac(n)/n,p),Z1=Mod((bernfrac(n+p-1)/(n+p-1)-bernfrac(n)/n)/p,p),A1=M1*Z0+M0*Z1,t=s-k+1);
    my(vL=valuation(La[exc[j]],p),As=Mod((t-1)!*(s-1)!/2^(2*s+1),p)*Mod(La[exc[j]]/p^vL,p));
    listput(out,[s,"v(Lalg)",vL,"vM(0),vM'(0)",lift(M0),lift(M1),"Z2(0),Z2'(0)",lift(Z0),lift(Z1),"A'(0)",lift(A1),
       "rho/p",if(A1!=0 && vL==1,lift(s-As/A1),"-")]));
  print([p,k,"arguments",#win,"exceptional",Vec(out),"tests",ntest]);
  #win
};
{
  my(total=0);
  foreach([[37,32],[59,44],[67,58],[101,68],[103,24],[131,22],[149,130],[157,62],[157,110],[233,84],[257,164],[263,100],[271,84],[283,20],[293,156],
           [307,88],[311,292],[347,280],[353,186],[353,300],[379,100],[379,174],[389,200],[401,382],[409,126],[421,240],[433,366],[461,196],[463,130],[467,94],[467,194],[491,292],[491,336],[491,338]],pk,
    total+=row(pk[1],pk[2]));
  print("total number of arguments: ",total);
}
quit;
