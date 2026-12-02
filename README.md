# Symmetric-Square L-Functions at Eisenstein Primes

Oren Ben-Bassat and Tony Pantev

Unpublished draft.

## [Read the current manuscript (PDF)](l-functions.pdf)

To follow the script links, [download the PDF](https://github.com/OrenXGitHub/symmetric-square-l-functions/raw/refs/heads/main/l-functions.pdf) and open it in a PDF viewer.

Let f be a level-one cuspidal eigenform of weight k congruent to the Eisenstein series E_k modulo a prime above p, and suppose that the cuspidal Hecke algebra at the Eisenstein maximal ideal is a discrete valuation ring of rank e. We prove a congruence, in the cyclotomic Iwasawa algebra, between the symmetric-square p-adic L-function of f and the product of its plus p-adic L-function with the Kubota–Leopoldt zeta function. On the branches away from the poles, the μ-invariants vanish together and the λ-invariants add. As a consequence, at interior critical points s satisfying explicit conditions, the ratio

```text
[L(Sym^2 f, s) / (zeta(s) L(f, s-k+1))] / [L(Sym^2 f, k) / (zeta(k) L(f, 1))]
```

is a unit congruent to −2/e, and its trace is congruent to −2. Exact computations confirm this in every case with dim S_k = 1 (for Δ and p = 691, for example, 108/637 ≡ −2), for all thirty-four irregular pairs with p < 500 (each of cuspidal rank one), and at the rank-two pair (p, k) = (547, 486). We also describe the number of congruent eigenforms on the Galois side, as an intersection number for ordinary deformations under Vandiver's conjecture, and we locate the zeros of the p-adic L-function at the arguments where the values are not units. The motivation is the determinant-line picture of special values of Kato and Fukaya–Kato, together with Kim's proposals to compare the arithmetic Chern–Simons functional with log L and an arithmetic Reidemeister torsion built from it with the L-value: these are the normalized values such a torsion must reproduce at Eisenstein points.

## arXiv

The arXiv link will be added here after submission.

## Computations

The scripts in [calculations](calculations/) reproduce every computation in Sections 8 to 10 of the paper. The [calculation guide](calculations/README.md) gives the commands, the paper location of each check and the expected output.

## Requirements

- PARI/GP 2.19.0 for the `.gp` scripts
- Python 3.10 or newer with SymPy 1.14.0 for `dim1_eisenstein_pole.py`

Create an isolated Python environment from this directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```
