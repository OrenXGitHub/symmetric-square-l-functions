\\ The endpoint congruence (B_k/2k) c_f(G_a G_b) = 1/e at (p,k) = (547,486), e = 2.
\\ X = u (G_a G_b - G_k) = u G_a G_b + E_k with u = B_k/(2k) is an integral cusp form.
\\ Its f-coefficient is read off with the Eisenstein spectral projector of T_2.
\\ gp -q -f -s 600M check-endpoint-547.gp < /dev/null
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
  my(ginv=lift(Mod(R*G,R*F)^(-1)),e_poly=ginv*R*G,e=subst(e_poly,x,N));
  if(e*e!=e || subst(R*F,x,N)*e!=0*e,error("Projection check"));
  [F,N,e,Q,C^-1,C[1,]]
}

eisenstein_series(a,L,R) = {
  \\ G_a = 1 - (2a/B_a) sum sigma_{a-1}(n) q^n, reduced modulo p^prec (needs p not dividing B_a)
  my(q='q,c=-2*a/bernfrac(a));
  R*(1+c*q*Ser(vector(L,n,sigma(n,a-1)),q)+O(q^(L+1)))
}

check_endpoint(p,k,a,b,prec) = {
  my(S=rank_two_projector(k,p,prec),F=S[1],N=S[2],e=S[3],d=#S[6],L=d+5,R=Mod(1,p^prec),q='q);
  if(valuation(bernfrac(a),p)!=0 || valuation(bernfrac(b),p)!=0,error("p divides B_a B_b"));
  my(u=bernfrac(k)/(2*k),Ga=eisenstein_series(a,L,R),Gb=eisenstein_series(b,L,R));
  my(Ek=R*(-u+q*Ser(vector(L,n,sigma(n,k-1)),q)+O(q^(L+1))));
  my(X=R*u*Ga*Gb+Ek);
  if(polcoef(X,0)!=0,error("X is not cuspidal"));
  my(V=vector(L,n,polcoef(X,n)),bvec=S[5]*V[1..d]~);
  for(n=d+1,L,if(sum(i=1,d,S[4][i][n]*bvec[i])!=V[n],error("q-expansion check fails at ",n)));
  my(x='x,xi=Mod(x,F),xi_conj=-polcoef(F,1)-xi,a1=S[6]);
  my(num=lift(a1*N*e*bvec)-xi_conj*lift(a1*e*bvec), cf=num/(xi-xi_conj));
  my(w=lift(cf), c0=polcoef(w,0), c1=polcoef(w,1));
  \\ c_f lies in Z_p[xi]; its residue modulo the uniformizer xi is c0 mod p
  if(valuation(c1,p)<0 || valuation(c0,p)<0,error("c_f(X) is not integral"));
  print([p,k,a,b,"c_f(X) mod uniformizer",lift(Mod(c0,p)),"1/e",lift(Mod(1/2,p)),"a_1(X) mod p",lift(Mod(polcoef(X,1),p))]);
}

check_endpoint(547,486,4,482,4);
check_endpoint(547,486,240,246,4);
