\\ Irregular pairs (p,k) with p < 2000: the valuation of B_k/k, and the existence of even
\\ a,b >= 4 with a+b = k and p not dividing B_a B_b (the hypothesis of Theorems A and C).
\\ Used in Corollary 10.11.
\\ gp -q -f -s 600M check-bernoulli-depth.gp < /dev/null
{
  my(B=bernvec(1000),bn(n)=B[n/2+1],pairs=0,deep=List(),noab=List(),primes=0,maxidx=0);
  forprime(p=5,2000,
    my(idx=0);
    forstep(k=2,p-3,2,
      if(valuation(bn(k),p)>0,
        pairs++; idx++;
        if(valuation(bn(k)/k,p)!=1,listput(deep,[p,k]));
        my(ok=0);
        forstep(a=4,k-4,2,if(valuation(bn(a),p)==0 && valuation(bn(k-a),p)==0,ok=1;break));
        if(!ok,listput(noab,[p,k]))));
    if(idx,primes++); maxidx=max(maxidx,idx));
  print("irregular primes below 2000: ",primes,"; irregular pairs: ",pairs,"; largest index of irregularity: ",maxidx);
  print("pairs with v_p(B_k/k) != 1: ",Vec(deep));
  print("pairs with no admissible (a,b): ",Vec(noab));
}
quit;
