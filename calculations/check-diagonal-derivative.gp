\\ Compare the arithmetic-diagonal coefficient from two ordinary weights
\\ with the value given by the pole congruence and the Rankin endpoint.
read("kernel-helpers.gp");

\\ Return the shifted T_2 factor and the T_2 and T_p operators
\\ on the Eisenstein block, in the first r q-coefficient coordinates.
eisenstein_operators(k, p, r) = {
  my(d = k\12 - (k%12 == 2), x = 'x, modulus = p^2);
  my(Q = q_basis(p, k, max(2*d, (r+1)*p), 2));
  my(C = matrix(d,d,i,j,Q[j][i]));
  my(B = matrix(d,d,i,j,Q[j][2*i] + if(i%2 == 0, 2^(k-1)*Q[j][i\2], 0)));
  my(N = C^-1*B - lift(Mod(1+2^(k-1),p))*matid(d));
  my(P = lift(charpoly(N,x)), G0 = Mod(P,p)\x^r);
  if(Mod(P,p) != x^r*G0 || polcoef(G0,0) == 0,
    error("Unexpected T_2 factor at ", [p,k]));
  my(diff = Mod((P-x^r*lift(G0))/p,p));
  my(F1 = lift(lift(Mod(diff*Mod(G0,x^r)^(-1),x^r))));
  my(G1 = lift((diff-F1*G0)\x^r));
  my(F = Mod(x^r+p*F1,modulus), G = Mod(lift(G0)+p*G1,modulus));
  if(F*G != Mod(P,modulus), error("Hensel factor check failed"));

  my(projector_image = subst(G,x,N));
  my(indices = matindexrank(Mod(lift(projector_image),p))[2]);
  if(#indices != r, error("Unexpected Eisenstein block rank"));
  my(E = Mat(vector(r,j,projector_image[,indices[j]])));
  if(subst(F,x,N)*E != 0*E, error("Block annihilator check failed"));

  my(coeff = (C*E)[1..r+1,]);
  my(first = coeff[1..r,], change = first^-1);
  my(T2_shift = (C*N*E)[1..r,]*change);
  my(p_coeff = matrix(r+1,d,i,j,Q[j][i*p])*E);
  my(T_p = p_coeff[1..r,]*change);
  if(coeff*change*T_p*first != p_coeff,
    error("Additional q-coefficient check failed at ", [p,k]));
  if(charpoly(T2_shift,x) != F, error("T_2 restriction check failed"));
  [lift(F), T2_shift, T_p];
};

diagonal_coordinate_difference(p,k) = {
  my(gamma = Mod(1+p,p^2));
  Mod(lift(gamma^(k+p-1)-gamma^k)/p,p);
};

period_inputs(p,k) = {
  my(beta = Mod(bernfrac(k)/(k*p),p));
  my(zeta_quotient = Mod((bernfrac(k+p-1)/(k+p-1)-bernfrac(k)/k)/p,p));
  if(!beta, error("Bernoulli quotient lacks the required valuation"));
  [beta,zeta_quotient];
};

check_rank_one(p,k) = {
  my(B = eisenstein_operators(k,p,1), B_next = eisenstein_operators(k+p-1,p,1));
  my(alpha = lift(B[3][1,1]), alpha_next = lift(B_next[3][1,1]));
  if(alpha%p != 1 || alpha_next%p != 1, error("Not an ordinary Eisenstein component"));
  my(alpha_derivative = Mod((alpha_next-alpha)/p,p)/diagonal_coordinate_difference(p,k));
  my(from_derivative = -alpha_derivative/2);
  my(period = period_inputs(p,k), vM = Mod((alpha-1)/p,p)/(2*period[1]));
  my(from_pole = vM*period[2]);
  if(from_derivative != from_pole, error("Arithmetic-diagonal values disagree"));
  print([p,k,alpha,alpha_next,lift(vM),lift(period[2]),lift(from_pole),lift(2*from_pole)]);
};

check_rank_two(p,k) = {
  my(x = 'x, B = eisenstein_operators(k,p,2), B_next = eisenstein_operators(k+p-1,p,2));
  my(Y = B[3]-matid(2), Y_next = B_next[3]-matid(2));
  my(F = lift(charpoly(Y,x)), F_next = lift(charpoly(Y_next,x)));
  if(valuation(polcoef(F,0),p) != 1 || valuation(polcoef(F_next,0),p) != 1 ||
    Mod(F,p) != x^2 || Mod(F_next,p) != x^2, error("U_p-1 polynomial fails Eisenstein test"));

  my(c0 = polcoef(F,0), c0_next = polcoef(F_next,0));
  my(c0_derivative = Mod((c0_next-c0)/p,p)/diagonal_coordinate_difference(p,k));
  my(from_derivative = c0_derivative/2);

  my(X = Mod(lift(B[2]),p), Ybar = Mod(lift(Y),p), pivot = matindexrank(X));
  if(#pivot[1] != 1, error("T_2 uniformizer reduction lacks rank one"));
  my(i = pivot[1][1], j = pivot[2][1], m = Ybar[i,j]/X[i,j]);
  if(m == 0 || Ybar != m*X, error("Uniformizer comparison failed"));
  my(period = period_inputs(p,k));
  my(vM_T2 = -Mod(polcoef(B[1],0)/p,p)*m/(2*period[1]));
  my(from_pole_T2 = vM_T2*period[2], from_pole_Up = m*from_pole_T2);
  if(from_pole_Up != from_derivative, error("Arithmetic-diagonal values disagree"));
  print("U_p-1 polynomials modulo p^2 at weights ", k, " and ", k+p-1, ": ", [F,F_next]);
  print("Rank two [c0(k)/p, c0(k+p-1)/p, c0 weight-coordinate derivative, m, vM(T2), Z2 quotient, D/U(T2), D/U(Up), doubled D/U(Up)]:");
  print([c0/p,c0_next/p,lift(c0_derivative),lift(m),lift(vM_T2),lift(period[2]),
    lift(from_pole_T2),lift(from_derivative),lift(2*from_derivative)]);
};

print("Rank one [p, k, a_p(k), a_p(k+p-1), vM, Z2 quotient, D/U, doubled D/U]:");
check_rank_one(37,32);
check_rank_one(59,44);
check_rank_one(101,68);
check_rank_one(157,62);
check_rank_one(157,110);
check_rank_two(547,486);
