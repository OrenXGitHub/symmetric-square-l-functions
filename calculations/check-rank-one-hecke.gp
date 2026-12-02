\\ For every irregular pair (p,k) with p < 500 (all of cuspidal rank one): the eigenvalues
\\ a_2(f) and a_p(f) of the eigenform f congruent to E_k, to precision p^2.
\\ (1) c_2 = (a_2(f) - 1 - 2^(k-1))/p mod p.  When it is nonzero, u = T_2 - 1 - 2^(k-1)
\\     generates the Eisenstein ideal and the Hecke algebra of M_k at the Eisenstein
\\     maximal ideal is Z_p[u]/(u(u - c)) with v_p(c) = 1 (Proposition 10.1, Computation 8.8).
\\ (2) eta_p = (a_p(f) - 1)/p mod p, beta_k = B_k/(kp) mod p, beta_{k+p-1} - beta_k, and
\\     the leading coefficient (A/U)(x^k) = eta_p (beta_{k+p-1} - beta_k)/(2 beta_k) mod p of
\\     L_p(Sym^2 f) at its trivial zero (Corollary 6.5, Computation 8.8).
\\ gp -q -f -s 2G check-rank-one-hecke.gp < /dev/null
read("kernel-helpers.gp");

row(p,k) = {
  my(prec=4,d=k\12-(k%12==2),L=max(2*d,p),R=Mod(1,p^prec));
  my(Q=q_basis(p,k,L,prec),C=matrix(d,d,i,j,Q[j][i]));
  my(T=C^-1*matrix(d,d,i,j,Q[j][2*i]+if(i%2==0,2^(k-1)*Q[j][i\2],0)));
  my(x='x,P=lift(charpoly(T,x)),root=lift(Mod(1+2^(k-1),p)),dp=Mod(subst(deriv(P,x),x,root),p));
  if(!dp,error("Eisenstein eigenvalue of T_2 is not simple modulo p"));
  for(n=1,prec-1,root+=p^n*lift(Mod(-(subst(P,x,root)/p^n),p)/dp));
  my(g=divrem(R*P,x-root)[1],e=subst(g,x,T)/subst(g,x,root));
  if(e*e!=e || e*T!=root*e,error("Spectral projector failed"));
  \\ coordinates of f: a column of e with unit first Fourier coefficient
  my(j0=0,y);
  for(j=1,d,my(a1=lift((C[1,]*e)[j])); if(a1%p,j0=j;break));
  if(!j0,error("No column with unit first coefficient"));
  y=e[,j0]/(C[1,]*e)[j0];
  my(an(n)=sum(i=1,d,Q[i][n]*y[i]));
  if(an(1)!=1 || an(2)!=R*root || an(4)!=an(2)^2-2^(k-1),error("Not the normalized eigenform"));
  my(c2=(root-1-2^(k-1))/p,ap=lift(an(p)));
  if(denominator(c2)!=1 || (ap-1)%p,error("Eisenstein congruence"));
  my(bk=Mod(bernfrac(k)/(k*p),p),dk=Mod((bernfrac(k+p-1)/(k+p-1)-bernfrac(k)/k)/p,p),eta=Mod((ap-1)/p,p));
  print([p,k,"a_2 mod p^2",root%p^2,"c_2",c2%p,"a_p mod p^2",ap%p^2,"eta_p",lift(eta),"beta_k",lift(bk),
         "beta_{k+p-1}-beta_k",lift(dk),"(A/U)(x^k)",lift(eta*dk/(2*bk))]);
  [c2%p!=0, lift(eta)!=0 && lift(dk)!=0]
};
{
  my(n2=0,nz=0,N=0);
  foreach([[37,32],[59,44],[67,58],[101,68],[103,24],[131,22],[149,130],[157,62],[157,110],[233,84],[257,164],[263,100],[271,84],[283,20],[293,156],
           [307,88],[311,292],[347,280],[353,186],[353,300],[379,100],[379,174],[389,200],[401,382],[409,126],[421,240],[433,366],[461,196],[463,130],[467,94],[467,194],[491,292],[491,336],[491,338]],pk,
    my(r=row(pk[1],pk[2])); N++; n2+=r[1]; nz+=r[2]);
  print("pairs: ",N,"; T_2 - 1 - 2^(k-1) generates the Eisenstein ideal at ",n2,"; simple trivial zero with unit leading coefficient at ",nz);
}
quit;
