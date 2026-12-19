# On Wu’s logarithmic correction for the three-dimensional dilute Bose gas

English research manuscript generated with Codex, 19 December 2026. The manuscript gives a proposed argument. Its general analytic estimates have not undergone independent mathematical review.

## Reading guide

The claim is about the dilute limit **after** the canonical thermodynamic limit. The kinetic energy of each particle is −Δ. For a hard sphere, the scattering length is the excluded pair distance. With γ = ρa³, the proposed result is

    e(ρ)/(4πaρ²) = 1 + 128√γ/(15√π) + 8(4π/3 − √3) γ log γ + O(γ).

The PDF is the primary document. The source file `wu.tex` includes the remaining TeX files in reading order. `LITERATURE.md` gives the search scope and distinguishes the thermodynamic claim from related results.

| Where to look | What to check |
|---|---|
| Sections 1–2 | Scaling, the grand-canonical bound, uniform local estimates and density-dependent weights |
| Section 3 | The limit under weighted selection, the scattering substitution, rigidity of the positive kernel and regularity in one coordinate |
| Sections 4–5 | The mean energy term, the zero mode, which particle labels must be distinct, and integration by parts |
| Section 6 | Gradient cancellation in the projection of the three-particle field, the ordinary fourth moment and pointwise density bounds |
| Sections 7–8 | The stopping estimates, finite scale enumeration and bounds for the two remaining singular tests |
| Sections 9–10 | Label coincidences in the square, error absorption and evaluation of the logarithmic coefficient |
| Section 11 | Uniform comparison along a path of fixed scattering length, equality of thermodynamic boundary conditions and monotone truncation |
| Appendix A | A shorter argument for the quotient, omitting the three refinements used for the sharper remainder |
| Appendix B | A proof of the finite inequalities by hand, using the accumulated cost minus the sum of the surviving frequency exponents |

For the coefficient alone, start with the table in Section 1.3 and read Appendix A before Section 6. The appendix shares the local rigidity proof, the moment recursion and the coefficient calculation with the main argument.

The local moment argument is arranged to avoid a circular estimate. Section 6 first defines X by ordinary moments and bounds the projection of the marked field using this definition. It then estimates X in terms of the residual square. The preliminary error quantity retains a small multiple of the first square. Section 9 bounds this quantity using the expansion of the second field’s norm. The only quoted many-body energy estimate is the smooth-potential upper bound in Theorem 1 of [Brooks, Oldenburg, Saint Aubin and Schlein](https://arxiv.org/abs/2506.04153).

## Build

Use a recent TeX Live installation with pdfLaTeX, Latin Modern, microtype, enumitem, mathtools and the usual AMS packages. From the directory containing this file, run

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error wu.tex
```

The result is `wu.pdf`. If latexmk is unavailable, run pdfLaTeX three times to settle the cross-references. No external graphics, bibliography database or shell escape are needed.

## Reproduce the checks

All four programs use the standard library of Python 3.9 or later. They require no network access. From the same directory run

```sh
python3 -B -IS -W error check_powers.py
python3 -B -IS -W error check_paths.py
python3 -B -IS -W error check_identities.py
python3 -B -IS -W error check_coefficient.py
```

* `check_powers.py` keeps the smallest exact cost for each sorted list. It checks 65, 125, 210 and 330 states after 0, 1, 2 and 3 steps.
* `check_paths.py` is a second implementation. It works in the opposite sign convention, uses the triangle rule and enumerates every path without minimizing by state. There are 2,011,771 depth-three paths. The minimum cost after all summation reserves is 768/128 = 6. The program also checks the stronger bound in Appendix B at 2,105,686 stopping choices, including 39 with cost exactly six before summation reserves.
* `check_identities.py` compares direct expressions with the factorial expansions on a positive five-particle trigonometric wave function with 181 Fourier modes. It uses exact rational arithmetic. The wave function is a test of universal algebraic identities.
* `check_coefficient.py` evaluates the two angular and radial integrals with Gauss–Legendre quadrature. The expected values are approximately 3.369292173505, 14.844118621539 and 19.653915177740 for A₀, D₀ and the Wu coefficient. Section 10 supplies the analytic evaluation.

The finite exponent inequalities are part of the proposed proof. Appendix B proves them without computation. The four programs are supplementary checks. None of them verifies the general analytic estimates. The file `checks.txt` contains the output from one clean run.
