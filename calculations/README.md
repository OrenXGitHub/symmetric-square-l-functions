# Reproducing the computations

The dimension-one Python script requires SymPy 1.14.0. The Selmer cup-product certificate uses only the Python standard library. The GP scripts were tested with PARI/GP 2.19.0. Several GP scripts read the local file [`kernel-helpers.gp`](kernel-helpers.gp), so run them from this directory. The flag `-f` suppresses local startup settings. PARI/GP can print an error and still exit with status zero, so check the output as well as the exit status.

```sh
python3 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
cd calculations
```

## Scripts used in the paper

| Script | Paper | Running time |
|---|---|---|
| [`dim1_eisenstein_pole.py`](dim1_eisenstein_pole.py) | Proposition 8.1, Example 8.2, the edge in dimension one | 2 s |
| [`check-edge-157.gp`](check-edge-157.gp) | Computation 8.4 | < 1 s |
| [`check-rank-one-ratios.gp`](check-rank-one-ratios.gp) | Computation 8.5, p < 300 | 15 s |
| [`check-rank-one-ratios-500.gp`](check-rank-one-ratios-500.gp) | Computation 8.5, 300 < p < 500 | 30 min |
| [`check-regular-branches-157.gp`](check-regular-branches-157.gp) | Computation 8.6 | < 1 s |
| [`check-endpoint-547.gp`](check-endpoint-547.gp) | endpoint at (547, 486) (Section 8.6) | < 1 s |
| [`check-sym2-rank-two.gp`](check-sym2-rank-two.gp) | Computation 8.7 | 1 min |
| [`check-rank-two-all-analytic.gp`](check-rank-two-all-analytic.gp) | Computation 8.7, last column | 1 min |
| [`check-five-rows.gp`](check-five-rows.gp) | Theorem 9.2(i) | < 1 s |
| [`check-exceptional-branches.gp`](check-exceptional-branches.gp) | Theorem 9.2(iii) | < 1 s |
| [`check-exceptional-all.gp`](check-exceptional-all.gp) | Computation 9.3 | 20 min |
| [`check-bernoulli-depth.gp`](check-bernoulli-depth.gp) | Corollary 10.11 | < 1 s |
| [`check-rank-one-hecke.gp`](check-rank-one-hecke.gp) | Computation 8.8 | < 1 s |
| [`check-parabolic-lattice.gp`](check-parabolic-lattice.gp) | Lemma 9.6 | < 1 s |
| [`check-selmer-cups.py`](check-selmer-cups.py) | Computation 9.8 and Theorem 9.9 | < 1 s |
| [`check-marked-hecke-547.gp`](check-marked-hecke-547.gp) | Computation 10.15 | < 5 s |

```sh
python3 -I dim1_eisenstein_pole.py
gp -q -f -s 600M check-edge-157.gp < /dev/null
gp -q -f -s 2G check-rank-one-ratios.gp < /dev/null
gp -q -f -s 6G check-rank-one-ratios-500.gp < /dev/null
gp -q -f -s 600M check-regular-branches-157.gp < /dev/null
gp -q -f -s 600M check-endpoint-547.gp < /dev/null
gp -q -f -s 600M check-sym2-rank-two.gp < /dev/null
gp -q -f -s 600M check-rank-two-all-analytic.gp < /dev/null
gp -q -f -s 600M check-five-rows.gp < /dev/null
gp -q -f -s 600M check-exceptional-branches.gp < /dev/null
gp -q -f -s 6G check-exceptional-all.gp < /dev/null
gp -q -f -s 600M check-bernoulli-depth.gp < /dev/null
gp -q -f -s 2G check-rank-one-hecke.gp < /dev/null
gp -q -f check-parabolic-lattice.gp < /dev/null
python3 -I check-selmer-cups.py
gp -q -f check-marked-hecke-547.gp < /dev/null
```

## Expected output

- [`dim1_eisenstein_pole.py`](dim1_eisenstein_pole.py): for each of the eight pairs (k, p) with dim S_k = 1 it prints one row per even s with k+2 <= s <= 2k-4. In the column `LHS/RHS (-2)` the entry is `1` (that is, Q_f(s)/Q_f(k) = -2 mod p) in all 58 rows with L(f, s-k+1) != 0, and `None` at the four central arguments s = 26 (k = 18), s = 32 (k = 22, both primes) and s = 38 (k = 26). At the edge s = 2k-2 it prints `c_f/lambda_k mod p` equal to p-1, that is -1. For k = 12 it prints a_1(C_{12,r}) = -180/7, -210, -1120, -20736/7 for r = 3, 5, 7, 9 and the period ratios L*(Delta,3)/L*(Delta,1) = 691/1620 and L*(Delta,5)/L*(Delta,1) = 691/2520.
- [`check-edge-157.gp`](check-edge-157.gp): `[157, 62, 0, -1, 92, 156]` and `[157, 110, 1, 0, 134, 54]`, that is p, k, v_p(a_0(C_k)), v_p(lambda_k), d mod p, and Q_f(2k-2)/Q_f(k) mod p.
- [`check-rank-one-ratios.gp`](check-rank-one-ratios.gp): one line per pair, for example `[37, 32, "admissible", 12, "residue -2 at", 12, "others", [[36, "branch", 0, 13], [58, "period", 0, 30]]]`. The second and third numbers agree in every line (12, 18, 24, 28, 10, 8, 60, 27, 50, 40, 78, 48, 40, 8, 74; 525 in all). Each entry of `others` gives s, the hypothesis that fails (`branch` for s = 0 mod p-1, `B_s/s`, `period` for the unit condition, or `L(f,t)=0`), the valuation of the ratio and its residue. The script stops with an error if an admissible ratio is not -2 mod p.
- [`check-rank-one-ratios-500.gp`](check-rank-one-ratios-500.gp): the same for the nineteen pairs with 300 < p < 500. The numbers of admissible arguments are 42, 142, 136, 87, 145, 47, 84, 96, 186, 60, 116, 178, 96, 62, 44, 94, 140, 163, 164 (2082 in all), and the `others` entries give the checks outside the five rows printed in Computation 8.5.
- [`check-regular-branches-157.gp`](check-regular-branches-157.gp): `[92, 94, 39, 1, 102, "undefined"]`, `[108, 0, 121, 0, 12, 155]`, `[110, 121, 0, 1, 57, 33]`, that is s, Z_1(x^s), Z_2(x^s), v_p(A(x^s)), the unit part of A(x^s), and Q_f(s)/Q_f(k), all mod 157.
- [`check-endpoint-547.gp`](check-endpoint-547.gp): for (a, b) = (4, 482) and (240, 246), c_f(X) is 274 = 1/2 modulo the uniformizer.
- [`check-sym2-rank-two.gp`](check-sym2-rank-two.gp): one row `[s, v(L* ratio), v_p(B_s/s), v(R), residue, trace residue, v(R+1)]` per even s with 486 < s < 970, then `Admissible: 237; excluded: 3` and `Other exceptions to (U): [[910, 2, 0, 181]]`. Every admissible row has residue 546 and trace residue 545, that is -1 and -2 mod 547. The excluded arguments are s = 546, 728, 816; the row for s = 910 has residue 181 and trace residue 362.
- [`check-rank-two-all-analytic.gp`](check-rank-two-all-analytic.gp): the scaled values H_{T_2} A(x^s) are units except at s = 728, 816, 910, where they have valuation 1 in the uniformizer.
- [`check-five-rows.gp`](check-five-rows.gp): for each of the five pairs it prints Lalg(k+2) mod p^2 (1335, 2522, 5129, 9865, 2301) and the list of arguments where Lalg(s) is not a unit, as `[s, valuation, unit part mod p^2]`. The lists are empty for (37, 32), (59, 44) and (157, 110); they are `[[80, 1, 537]]` for (101, 68) and `[[92, 1, 24605], [110, 1, 12868]]` for (157, 62). The numbers of arguments are 1, 6, 15, 29, 22.
- [`check-exceptional-branches.gp`](check-exceptional-branches.gp): for the rows (101, 68) and (157, 62) it reports that all projected masses at conductor p^2 are divisible by p, prints `v M(x^(k+2))` (37 and 4), four test lines per row in which the value of v M(x^s) from the period polynomial agrees with the value from the conductor-p^2 sum (the script stops with an error otherwise), and one line per exceptional argument:
  - `s=80: v M(0), v M'(0) = 0, 92;  Z_2(0), Z_2'(0) = 57, 58;  A'(0) = 93;  v_p(Lalg(s)) = 1, A(x^s)/p = 4;  rho/p = 30`
  - `s=92: v M(0), v M'(0) = 0, 52;  Z_2(0), Z_2'(0) = 39, 92;  A'(0) = 144;  v_p(Lalg(s)) = 1, A(x^s)/p = 102;  rho/p = 124`
  - `s=110: v M(0), v M'(0) = 67, 34;  Z_2(0), Z_2'(0) = 0, 51;  A'(0) = 120;  v_p(Lalg(s)) = 1, A(x^s)/p = 57;  rho/p = 137`

  All residues are modulo p.
- [`check-bernoulli-depth.gp`](check-bernoulli-depth.gp): `irregular primes below 2000: 121; irregular pairs: 155; largest index of irregularity: 3`, then two empty lists: no pair has v_p(B_k/k) different from 1, and every pair has even a, b >= 4 with a + b = k and p not dividing B_a B_b.
- [`check-exceptional-all.gp`](check-exceptional-all.gp): one line per pair, `[p, k, "arguments", n, "exceptional", [...], "tests", 6]`, and at the end `total number of arguments: 1504`. The exceptional lists are empty for 18 pairs. The 21 exceptional entries have the form `[s, "v(Lalg)", 1, "vM(0),vM'(0)", a, b, "Z2(0),Z2'(0)", c, d, "A'(0)", e, "rho/p", f]`; for example `[80, "v(Lalg)", 1, "vM(0),vM'(0)", 0, 92, "Z2(0),Z2'(0)", 57, 58, "A'(0)", 93, "rho/p", 30]` for (101, 68). The script stops with an error if a zeroth moment disagrees with the period polynomial.
- [`check-rank-one-hecke.gp`](check-rank-one-hecke.gp): one line per pair with `a_2 mod p^2`, `c_2`, `a_p mod p^2`, `eta_p`, `beta_k`, `beta_{k+p-1}-beta_k` and `(A/U)(x^k)`; for example `[37, 32, "a_2 mod p^2", 504, "c_2", 2, "a_p mod p^2", 667, "eta_p", 18, "beta_k", 1, "beta_{k+p-1}-beta_k", 21, "(A/U)(x^k)", 4]`. The last line is `pairs: 34; T_2 - 1 - 2^(k-1) generates the Eisenstein ideal at 34; simple trivial zero with unit leading coefficient at 34`.

- [`check-parabolic-lattice.gp`](check-parabolic-lattice.gp): the index has valuation one in every row, and `(a_2(f)-1-2^(k-1))/p mod p` is `2, 1, 5, 66, 110` in row order.
- [`check-selmer-cups.py`](check-selmer-cups.py): the Steinberg relation ranks are `8, 13, 24, 37, 37`, and `q(3)` is `26, 45, 56, 85, 7` in row order. The two cup-product zeros occur at `t = 13` in the row `(101, 68)` and `t = 31` in the row `(157, 62)`. The Bernoulli zero occurs at `t = 49` in the row `(157, 62)`. The last line is `Acyclic cases: 70`.
- [`check-marked-hecke-547.gp`](check-marked-hecke-547.gp): the Eisenstein block has dimension three and `tau` has nilpotence order three. The last line is `["q", 5471, "ab", 250, "T_q coordinates", [0, 362, 148], "scale", 229, "coefficient ratio", 349]`.

## Further scripts

The script [`check-pole-moment.gp`](check-pole-moment.gp) checks Theorem 6.5(i) and Corollary 6.6 (the branch c = 0) in rank one at (37, 32) and (59, 44). The script [`check-diagonal-derivative.gp`](check-diagonal-derivative.gp) checks a formula for the weight derivative of the U_p-eigenvalue at the trivial zero, which is not used in the paper.

The following checks concern pole branches or diagonal trivial zeros.

- [`check-dimension-one-diagonal.gp`](check-dimension-one-diagonal.gp): one row per pair, `[p, k, a_p mod p^2, beta_k, beta_{k+p-1}-beta_k, v M(x^k), (A/U)(x^k), A(x^{2k-2})]`, all residues mod p; the seventh entries are 51, 299, 16121, 198, 24, 74, 413, 318114.
- [`check-rank-two-pole-direct.gp`](check-rank-two-pole-direct.gp): `Binomial coefficient conversion H A(x^(p-1)): 446` and `Independent Fermat moment lift v Mflat: 446`.
- [`check-rank-two-minus-pole-direct.gp`](check-rank-two-minus-pole-direct.gp): the minus-symbol value at x^k is 408 and the Kubota–Leopoldt value J(0)D_k(0) is 408 mod 547.
- [`check-rank-two-endpoint-coordinate.gp`](check-rank-two-endpoint-coordinate.gp): `U_p-1/xi residue: 477`, `Dk(0) = 139`, `(H A/U)(0) = 270`.
