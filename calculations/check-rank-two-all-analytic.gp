\\ Independent local calculations in the ramified Eisenstein factor.
\\ q-expansion spectral projection for symmetric-square values.
\\ Integral Manin-symbol lattice for completed standard L-value ratios.
\\ gp -q -s 600M check-sym2-rank-two.gp
read("kernel-helpers.gp");

rank_two_projector(k,p,prec) = {
  my(d=k\12-(k%12==2),Q=q_basis(p,k,2*d,prec),C=matrix(d,d,i,j,Q[j][i]),R=Mod(1,p^prec));
  my(B=matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)));
  my(x='x,x0=lift(Mod(1+2^(k-1),p)),N=C^-1*B-x0*matid(d),P=lift(charpoly(N,x)),G0=Mod(P,p)\x^2);
  if(Mod(P,p)!=x^2*G0 || polcoef(G0,0)==0,error("No isolated rank-two block"));
  my(F=x^2,G=lift(G0),inv=Mod(G0,x^2)^(-1),diff,fcorr,gcorr);
  for(n=1,prec-1,
    diff=Mod((P-F*G)/p^n,p);
    fcorr=lift(lift(Mod(diff,x^2)*inv));
    gcorr=lift((diff-fcorr*G0)\x^2);
    F+=p^n*fcorr;G+=p^n*gcorr);
  if(R*F*G!=R*P,error("Factor Hensel check"));
  my(ginv=lift(Mod(R*G,R*F)^(-1)),e_poly=ginv*R*G,e=matid(d)*0);
  e=subst(e_poly,x,N);
  if(e*e!=e || subst(R*F,x,N)*e!=0*e,error("Projection check"));
  [F,N,e,e_poly,Q,C^-1,C[1,],x0]
}

period_block(p,k,prec,S) = {
  my(M=msinit(1,k,1),C=mscuspidal(M),d=#C[1],w=k-2,T2=mshecke(M,2,C),top=100);
  my(js=vector(w/2+1,i,2*(i-1)),polys=vector(d,j,mseval(M,C[1][,j],[0,oo])));
  my(W0=matrix(#js,d,i,j,polcoef(polys[j],w-js[i])),W=W0*(1+O(p^top)),B=matid(d));
  my(pivots=vector(d),pivotvalue,pivotv,row,col,temp);
  for(j=1,d,
    pivotv=oo;
    for(m=j,d, for(i=1,#js,
      if(valuation(W[i,m],p)<pivotv,pivotv=valuation(W[i,m],p);row=i;col=m)));
    if(pivotv==oo,error("Non-full-rank map to periods"));
    if(j!=col,temp=W[,j];W[,j]=W[,col];W[,col]=temp;temp=B[,j];B[,j]=B[,col];B[,col]=temp);
    pivots[j]=row;pivotvalue=W[row,j];
    W[,j]/=pivotvalue;B[,j]/=pivotvalue;
    for(m=j+1,d,temp=W[row,m];W[,m]-=temp*W[,j];B[,m]-=temp*B[,j]);
  );
  my(WP=matrix(d,d,i,j,W[pivots[i],j]),image=W0*T2*B);
  my(thisT=WP^-1*matrix(d,d,i,j,image[pivots[i],j]));
  for(i=1,d,for(j=1,d,
    if(valuation(thisT[i,j],p)<0 || padicprec(thisT[i,j],p)<prec,error("T2 integrality or precision failure"))));
  my(N=Mod(lift(thisT),p^prec)-S[8]*matid(d),W_mod=Mod(lift(W),p^prec),F=S[1],x='x);
  if(charpoly(N,x)!=charpoly(S[2],x),error("Period Hecke characteristic polynomial disagrees"));
  my(e=subst(S[4],x,N),A=W_mod*N*e,Z=W_mod*e,xi=Mod(x,F),xi_conj=-polcoef(F,1)-xi);
  if(e*e!=e || subst(Mod(1,p^prec)*F,x,N)*e!=0*e,error("Period projector check"));
  col=0;
  for(j=1,d,
    if(lift(Mod(lift(A[1,j]),p)),col=j;break));
  if(!col,error("No unit boundary period in the projected eigenvectors"));
  my(vals=vector(#js,i,lift(A[i,col])-xi_conj*lift(Z[i,col])));
  for(i=1,#js,vals[i]/=binomial(w,js[i]));
  vals
}

cohen_modular(k,r,L,p,prec) = {
  my(R=Mod(1,p^prec),B=R*bernpol(r,'u),hs=Map(),scale=1,ber0=bernfrac(2*r)/(2*r),H);
  if(valuation(ber0,p)<0,scale=p^(-valuation(ber0,p)));
  H=vector(4*L+1,i,
    my(n=i-1,d0=-n,D,C,f,s=0);
    if(n==0,-R*(scale*ber0),
      if(d0%4!=0 && d0%4!=1,0,
        D=coredisc(d0);C=abs(D);f=sqrtint(d0/D);
        if(!mapisdefined(hs,D,&s),
          for(a=1,C,s+=kronecker(D,a)*subst(B,'u,R*a/C));
          s*=-(R*C)^(r-1)/r;mapput(hs,D,s));
        scale*s*sumdiv(f,b,moebius(b)*kronecker(D,b)*b^(r-1)*sigma(f/b,2*r-1)))));
  my(V=vector(L,n,sum(t=-sqrtint(4*n),sqrtint(4*n),gegenbauer_coefficient(r,k-r-1,Mod(t,p^prec),Mod(n,p^prec))*H[4*n-t^2+1])));
  [scale,V]
}

vpi(z,p) = {
  my(w=lift(z),a=polcoef(w,0),b=polcoef(w,1));
  min(if(a,2*valuation(a,p),oo),if(b,1+2*valuation(b,p),oo))
}

value_residue(z,p) = {
  if(vpi(z,p)<0,"nonintegral",lift(Mod(polcoef(lift(z),0),p)))
}

check_rank_two() = {
  my(p=547,k=486,prec=5,S=rank_two_projector(k,p,prec),F=S[1],x='x,xi=Mod(x,F),xi_conj=-polcoef(F,1)-xi);
  print("Shifted Eisenstein factor modulo ",p^prec,": ",F);
  if(valuation(polcoef(F,0),p)!=1 || valuation(polcoef(F,1),p)<1,error("Factor is not Eisenstein"));
  my(periods=period_block(p,k,prec,S),N=S[2],e=S[3],C=S[6],a1=S[7],d=#S[5],count=0,excluded=0);
  my(a1e=a1*e,a1Ne=a1*N*e,derivative=xi-xi_conj,tmp);
  print("Boundary period valuation ",vpi(periods[1],p));
  my(slist=[488,490,492,494,496,498,500,502,510,520,530,546,560,580,600,620,650,680,700,720,728,740,752,760,762,780,800,816,826,840,860,880,900,920,940,960,966,968],fail_u=List());
  if(rank_two_all==1,slist=vector(241,i,486+2*i));
  foreach(slist,s,
    my(t=s-k+1,j=t-1,r=periods[j/2+1],val_r=vpi(r/periods[1],p));
    if(s==728,
      if(val_r!=oo,error("central period should be zero"));
      print("s=",s," central zero; quotient undefined");excluded++;next);
    if(val_r==oo,
      print("s=",s," period zero to working precision; quotient skipped");
      listput(fail_u,[s,val_r]);next);
    my(K=cohen_modular(k,t,d+5,p,prec),V=K[2],b=S[6]*V[1..d]~);
    for(n=d+1,d+5,if(sum(i=1,d,S[5][i][n]*b[i])!=V[n],error("Additional q-coefficient check at ",s)));
    my(cf=(lift(a1Ne*b)-xi_conj*lift(a1e*b))/(K[1]*derivative));
    my(R=-cf*((k-1)*s*(2*k-2-s)!*(t-1)!/(2*k!))*(bernfrac(k)/bernfrac(s))*periods[1]/r);
    my(vB=valuation(bernfrac(s)/s,p),v_R=vpi(R,p),residue=value_residue(R,p),trace_residue=lift(Mod(trace(R),p)));
    print([s,val_r,vB,v_R,residue,trace_residue, vpi(R+1,p)]);
    if(s==546 || s==816,excluded++;next);
    if(val_r>1,listput(fail_u,[s,val_r,v_R,residue]);next);
    count++;
    if(val_r!=1 || vB!=0 || v_R!=0 || residue!=p-1 || trace_residue!=p-2,error("Unexpected admissible result at ",s));
  );
  print("Admissible: ",count,"; excluded: ",excluded);
  print("Other exceptions to (U): ",Vec(fail_u));
};

period_coefficients(p,k,vals) = {
  my(w=k-2,z='z,vals_signed=vals/vals[1],R=Mod(1,p));
  my(coeff0=vector(w+1),coeff1=vector(w+1));
  for(j=1,#vals,
    my(a=lift(vals_signed[j])*binomial(w,2*(j-1)));
    coeff0[w-2*(j-1)+1]=R*polcoef(a,0);
    coeff1[w-2*(j-1)+1]=R*polcoef(a,1);
  );
  my(P0=Polrev(coeff0,z),P1=Polrev(coeff1,z));
  my(V=vector(p,i,subst(P0,z,Mod(i-1,p))),W=vector(p,i,subst(P1,z,Mod(i-1,p))));
  my(power=vector(p,i,Mod(i-1,p)^w),inverse=vector(p,i,if(i==1,0,Mod(i-1,p)^(-1))));
  my(E0=matrix(p,p,i,j,if(i==1,power[j],power[i]*V[1+lift((j-1)*inverse[i])])));
  my(E1=matrix(p,p,i,j,if(i==1,0,power[i]*W[1+lift((j-1)*inverse[i])])));
  [lift(E0),lift(E1)]
};

euclid_sum(a,q,p,E0,E1) = {
  my(n=a,d=q,u=0,v=0,d0=1,d1=0);
  while(d,
    my(t=n\d,d2=(d0+t*d1)%p,r=n-t*d);
    u+=E0[d2+1,d1+1];v+=E1[d2+1,d1+1];
    d0=d1;d1=d2;n=d;d=r;
  );
  [-u,-v]
};

Mellin(p,k,E0,E1) = {
  my(q=p^2,weights=vector(p,i,if(i==1,0,lift(Mod(i-1,p)^(-k)))),rawM=0,rawD=0,raw0=0);
  my(num0=0,num1=0,den0=0,den1=0,ct0=0,ct1=0);
  for(a=1,q-1,
    my(a0=a%p);
    if(a0,
      my(v=euclid_sum(a,q,p,E0,E1), qP=(lift(Mod(a,q)^(p-1))-1)/p, w=weights[a0+1], a2=a0^2%p);
      num0-=w*qP*v[1];num1-=w*qP*v[2];
      den0+=a2*v[1];den1+=a2*v[2];
      ct0+=w*v[1];ct1+=w*v[2];
    )
  );
  [Mod([num0,num1],p),Mod([den0,den1],p),Mod([ct0,ct1],p)]
};

interpolation_kernel(p,k,s,S,prec) = {
  my(t=s-k+1,N=S[2],e=S[3],a1=S[7],F=S[1],xi=Mod(x,F),xi_conj=-polcoef(F,1)-xi);
  my(d=#S[5],K=cohen_modular(k,t,d+5,p,prec),V=K[2],b=S[6]*V[1..d]~);
  for(n=d+1,d+5,if(sum(i=1,d,S[5][i][n]*b[i])!=V[n],error("Additional q-coefficient check at ",s)));
  my(Hcf=(lift(a1*N*e*b)-xi_conj*lift(a1*e*b))/K[1]);
  -Hcf/(8*binomial(k-2,s-k))
};

main() = {
  my(p=547,k=486,j=2,prec=5,S=rank_two_projector(k,p,prec),F=S[1]);
  my(vals=period_block(p,k,prec,S),coeff=period_coefficients(p,k,vals),M=Mellin(p,k,coeff[1],coeff[2]));
  print("Mellin moments [fiber, reference, constant], each [1,uniformizer]: ",M);
  my(r1=Mod(polcoef(lift(vals[2]/vals[1]),1),p),beta=Mod(bernfrac(k)/(k*p),p),g0=Mod(polcoef(F,0)/p,p));
  my(vMref=-g0*r1/(2*beta));
  my(vMflat=vMref*M[1][2]/M[2][2]);
  my(HAlift=value_residue(interpolation_kernel(p,k,p-1,S,prec),p));
  my(HAref=value_residue(interpolation_kernel(p,k,k+2,S,prec),p),Z2ref=-Mod(bernfrac(k+2)/(k+2),p));
  print("r1 from period, vM(x^(k+2)), H A_ref/Z2_ref: ",[r1,vMref,Mod(HAref,p)/Z2ref]);
  print("Binomial coefficient conversion H A(x^(p-1)): ",HAlift);
  print("Independent Fermat moment lift v Mflat: ",lift(vMflat));
  if(M[1][1] || M[2][1] || M[3][1] || M[3][2],error("Mellin coefficient precision check"));
  if(vMref!=Mod(HAref,p)/Z2ref || lift(vMflat)!=HAlift,error("Lifted residue mismatch"));
  print("All residue checks agree.");
};
{
my(p=547,k=486,prec=5,S=rank_two_projector(k,p,prec),nonunits=List());
forstep(s=k+2,2*k-4,2,
  my(A=interpolation_kernel(p,k,s,S,prec),v=vpi(A,p));
  if(v!=0,listput(nonunits,[s,v,trace(A)]));
);
print("s, v_pi(H A), Trace(H A) at nonunits: ",Vec(nonunits));
}
