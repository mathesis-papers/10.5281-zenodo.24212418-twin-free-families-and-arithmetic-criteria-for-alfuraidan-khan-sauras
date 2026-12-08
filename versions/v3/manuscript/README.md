# Theta-graph spectral multiplicities

Haobo Ma — ChronoAI Pte Ltd, Singapore  
Wenlin Zhang — National University of Singapore; ChronoAI Pte Ltd, Singapore

Stable note ID: `aks2610-twin-free-theta-separation`. Revision 3, 24 November 2026.
The manuscript and accompanying source are licensed under Creative Commons
Attribution 4.0 International (`cc-by-4.0`).

## Statements and coverage

Path lengths count edges. The note answers Problem 30 and treats the indicated
classes in Problem 29 of Alfuraidan–Khan–Sauras-Altuzarra,
*Metric dimension and maximum eigenvalue multiplicity of graph Laplacians*,
arXiv:2610.26875v1, Section 9, p.27:
<https://arxiv.org/abs/2610.26875v1>.

- For every simple theta graph, both maximum spectral multiplicities are at most two.
- The metric-dimension-three families are exactly Theta(m,m,m) and Theta(m,m,m+2),
  m >= 2; neither satisfies either spectral equality. This uses the metric
  classification of Knor–Sedlar–Škrekovski, arXiv:2203.07335v1, Theorems 8 and 14.
- Theta(3,3,r), r >= 2, has the complete residue classification in the note.
  In particular Theta(3,3,6k+4), k >= 1, is connected and twin-free, with
  (dim,mm_L,mm_Q) = (2,2,1).
- Theta(n,n+1,n+1), n >= 2, has dim = mm_L = 2, and mm_Q = 1 for even n and
  2 for odd n. The repeated Laplacian parameters are the roots of
  p_n + 2 p_(n-1); the sole repeated signless eigenvalue for odd n is 2.
- For three distinct mixed-parity lengths at least two, the gcd-and-parity
  formula lists every double eigenvalue. Nonsingular eigenvalues are simple.
  The triples Theta(2,b,c), b >= 4 even, c >= 3 odd, separate exactly when
  b = 2 modulo 4: L only for c = 3 modulo 4 and Q only for c = 1 modulo 4.
- Attaching one equal positive-length pendant path at each vertex of K_(1,3,3)
  and K_2 join (2K_2) gives twin-free infinite families with respective triples
  (4,4,5) and (3,2,3). The rooted-product ingredients and base examples are
  credited in the manuscript.
- The threshold-2 signless specialization, modular lower bound and equitable
  subspace example retain the cited earlier results and their hypotheses.

These all-parameter statements have written proofs. The exact finite
computations below corroborate them over their stated ranges.

## Formal statement

The declaration
`D5.S3.Combinatorics.SpectralGraph.TwinFreeThetaSeparation.result`
in the following pinned Lean file concludes existence and pairwise
nonisomorphism of an infinite family of connected twin-free graphs with
exactly one equality:
<https://github.com/the-omega-institute/trureturing/blob/d9bb8a406783c5222849b798f3c2ab738f653d75/D5/S3/Combinatorics/SpectralGraph/TwinFreeThetaSeparation.lean>.
Its witnesses are Theta(3,3,6k+4), k >= 1. The full classifications, the
uniform bound, the adjacent-length family and the rooted-path and module
consequences have the written proofs in `note.tex`.

## Build the PDF

The single main source is `note.tex`. Build with Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively, use a standard LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error note.tex
pdflatex -interaction=nonstopmode -halt-on-error note.tex
```

The bibliography is included in the TeX source; BibTeX is unnecessary.

## Exact computations

Use Python 3.13 with the packages in `requirements.txt`. All arithmetic is
integer or rational polynomial arithmetic, with exact graph distances and
minimal polynomials for selected cosine values. Each command uses one process.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
mkdir -p recomputed
python3 verify.py --output recomputed/checks.json > recomputed/checks.stdout
cmp checks.json recomputed/checks.json
python3 theta_census.py --maximum 12 --direct-check --output recomputed/theta-census.json
cmp theta-census.json recomputed/theta-census.json
python3 check_singular.py --maximum 12 --output recomputed/arithmetic-checks.json
cmp arithmetic-checks.json recomputed/arithmetic-checks.json
cp extended-check.json recomputed/expected-extended-check.json
python3 verify_extended.py
cmp extended-check.json recomputed/expected-extended-check.json
```

The finite domains are:

| Checker | Exact domain and assertions |
| --- | --- |
| `verify.py` | Theta(3,3,r) for every 2 <= r <= 40, all 24 singular systems, endpoint identities, exceptional r=2 factors, threshold-2 multiplicity, and both rooted-path bases for attached lengths 1 through 4. |
| `theta_census.py` | All 352 simple triples 1 <= a <= b <= c <= 12 with b >= 2; direct determinants, exhaustive metric dimensions, equal-length and adjacent-length spectral assertions for parameters 2 through 30. |
| `check_singular.py` | The same 352 triples and both matrices: 704 direct determinant comparisons and exact singular-factor matches; all 135 distinct mixed-parity triples with minimum length two have no nonsingular repeated factor. |
| `verify_extended.py` | All 765 distinct mixed-parity triples with lengths in 2 through 20; 1,530 matrix cases, complete arithmetic-factor agreement and absence of nonsingular repetitions. |

The first census has (both, L only, Q only, neither) counts (65,57,21,209).
For the 286 triples with minimum length two these are (52,49,18,167), and
for the 135 distinct mixed-parity triples they are (8,26,12,89).

`source-manifest.json` gives sizes and SHA-256 values for every other archive
member. `checks.json`, `theta-census.json`, `arithmetic-checks.json` and
`extended-check.json` are the concise exact outputs for comparison.

## Remaining scope

A complete arithmetic classification of the remaining repeated-length and
direct-edge cases is not asserted. Problems 28 and 32 receive the mechanisms
and lower bounds described in the manuscript; Problems 31 and 33 remain
outside its conclusions. These finite computations do not substitute for
the all-parameter written proofs.
