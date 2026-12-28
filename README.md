# Explicit bounds for minimal log discrepancies

*Ramified regular surfaces in mixed characteristic, Newton-nondegenerate rings and effective termination*

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026  
Qian Peng is the sole corresponding author ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)).

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

## Results

A witness is a prime divisor centered at the closed point. It computes the minimal log discrepancy when the infimum is nonnegative and has negative discrepancy otherwise. The paper bounds the ambient log discrepancy of a witness on the original germ. For exponents and boundary coefficients in a fixed positive set satisfying the descending chain condition, it also proves the ascending chain condition and uniform ideal-adic constancy within each stated class.

| Setting | Scope | Where to look |
| --- | --- | --- |
| Excellent regular local surfaces | Arbitrary weighted ideals and residue fields, including ramified mixed characteristic | Theorem 1.1 and Section 2 |
| Complete regular local rings of fixed dimension | Simultaneous Newton nondegeneracy, including monomial ideals, in every characteristic | Theorem 1.2(i) and Sections 3–4 |
| Complete regular local rings of fixed dimension | Arbitrary factors of total weighted ordinary order at most one | Theorem 1.2(ii) and Section 2.5 |
| Smooth germs over perfect fields and tame finite quotients over algebraically closed fields | Characteristic zero or sufficiently large positive characteristic, with every prime covered in dimension two | Theorem 1.3 and Sections 5–10 |
| Complete equicharacteristic regular local rings with perfect residue field | The same characteristic range as for smooth germs | Section 10.4 |
| Computation of uniform bounds | Exact finite rational or real algebraic inputs, or the effective gap data specified in the paper | Theorem 1.4 and Sections 7 and 10.5 |

For the regular surface example with coefficients $I=\{1/2,2/3\}$, the smallest sum above one is $7/6$. The bound gives $B_2=14$ point blowups, ambient discrepancy at most $D_2=2^{14}=16{,}384$ and congruence level $N=32{,}769$. Equation (19) gives a separate bound for tame quotient surfaces.

The results leave open arbitrary ideals in dimension at least three at the excluded primes and in mixed characteristic. They give no general wild quotient theorem. Section 11 explains the obstructions and why approximations to real coefficients alone cannot yield uniform bounds.

## Run the exact checks

Use Python 3.9 or later. The script uses only the standard library and needs no network connection or input files. From the release directory, run

```sh
python3 -B verify.py
```

A successful run exits with status 0 and ends with

```text
Surface example I={1/2,2/3}: D = 16384 N = 32769
PASS. These finite checks do not certify the general proofs.
```

| Finite calculation | Cases |
| --- | ---: |
| Frobenius projection profiles | 1,652 |
| Triangular substitutions on residue tuples | 1,463 |
| Artin–Schreier pole reductions | 1,600 |
| Exhaustive short principal parts | 182 |
| Weak and strict target comparisons | 46,632 |
| Integer period profiles | 10,800 |
| Proximity-compatible surface paths through at most eight blowups | 9,167 |
| Primitive reductions of quotient weights | 36,288 |
| Sector row comparisons | 825 |
| Two-variable minima on finite rectangles | 3,456 |
| Primitive ray constructions | 1,979 |
| Binomial Newton face differential comparisons | 7,916 |
| Taylor gain targets | 21,600 |
| Congruence comparisons at monomial weights | 19,008 |
| Ray pairs in the ramified example with singular initial form | 128 |

The script also checks three feasible first steps of the integer recursion in (8) and 27 choices of gaps between intercepts. The geometric proofs and termination of the general first-order search are in the manuscript. The script neither implements the full search nor constructs resolutions. It draws no conclusions about geometric dimension from finite-field point counts.

## Rebuild the paper

The bibliography is embedded in `main.tex`. Use a recent TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages, `mathtools`, `geometry`, `microtype`, `enumitem`, `fancyhdr` and `hyperref`. The following commands put the rebuilt PDF and intermediate files in a temporary directory.

```sh
build_dir=$(mktemp -d)
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -file-line-error \
        -output-directory="$build_dir" main.tex || exit 1
done
printf '%s\n' "$build_dir/main.pdf"
```

The release was built with pdfTeX 1.40.29 from TeX Live 2026. Other engine, font or package versions can change the PDF bytes.

## Integrity and citation

Run `shasum -a 256 -c SHA256SUMS.txt` on macOS or `sha256sum -c SHA256SUMS.txt` on Linux. The [manifest](SHA256SUMS.txt) covers the paper, LaTeX source, verifier, README and CFF record. It excludes itself and the [Zenodo metadata](.zenodo.json).

For the paper, cite Peiwei Wu and Qian Peng, *Explicit bounds for minimal log discrepancies: Ramified regular surfaces in mixed characteristic, Newton-nondegenerate rings and effective termination*, December 28, 2026, v1.0.0. The [CFF 1.2.0 record](CITATION.cff) describes the verification release as a dataset.

The [companion paper](https://doi.org/10.5281/zenodo.25709133) gives related results on complex klt threefolds, smooth germs and tame quotient germs. Its DOI identifies that separate work. All arguments needed from the companion are included here.

Suggested repository [zxcipo753/shokurov-mld-acc-mixed-characteristic-and-explicit-bounds](https://github.com/zxcipo753/shokurov-mld-acc-mixed-characteristic-and-explicit-bounds).
