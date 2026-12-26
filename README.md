# eml★ — Minimal Anti-Holomorphic Extension of the EML Sheffer Operator

**Author:** Anthony Monnerot  
**Date:** May 2, 2026  
**Extension of:** Odrzywołek (arXiv:2603.21852v2)

---

## What eml★ adds

Odrzywołek's EML operator is `eml(x, y) = exp(x) − Log(y)`, with the principal logarithm. eml★ keeps the same
binary form and conjugates the second input:

```text
eml★(x, y) = exp(x) − Log(conj(y))
```

Conjugation reflects a complex number across the real axis: `2 + 3i` becomes `2 − 3i`. For a real second input,
the two operators agree wherever they are defined.

- **eml alone does not give conjugation.** No tree built from eml, the constant `1` and the input `z`, with finite
  values, equals `conj(z)` on any nonempty open subset of ℂ. The same holds for `Re(z)`, `Im(z)` and `|z|²`. See
  [Background](#background) for the argument. Agreement on sets with empty interior, such as the real axis, is
  possible.
- **eml★ alone does.** A 101-symbol tree built from eml★, `1` and `z` equals `conj(z)` for every `z ≠ 0` in strict
  evaluation (every intermediate value is finite). At `z = 0` this tree is undefined. See
  [report §17](FINDINGS_20261119_branch_safety_certificate.md) and the
  [standalone verifier](star_only_mirror_101.py).
- **In extended evaluation, zero is included.** A separate 53-symbol tree built from eml★, `1` and `z` equals
  `conj(z)` for every `z` in ℂ, under stated rules for infinities (`Log 0 = ∞₋`, `exp ∞₋ = 0`, …). It passes
  through infinite intermediate values for **every** input, not only at zero, so strict evaluation always refuses it.
  It is not a shorter version of the 101-symbol tree: the two sizes belong to different evaluation rules.

The Lean 4 certificate verifies the 101-symbol mirror for every nonzero input and its refusal at zero, the 53-symbol
mirror in extended evaluation for every complex input, and the EML-only obstructions for conjugation, real part and
imaginary part. The 53-symbol tree’s strict refusal follows by inspecting its fixed Log(0) subtree. The obstruction
for `|z|²` uses the written argument below.

Certificate, one file that depends only on Mathlib:
[`lean/EmlStarMirrors.lean`](lean/EmlStarMirrors.lean). The file was written with AI assistance and has not been
reviewed by a human mathematician.

Tree sizes count every leaf and every gate of the fully expanded tree. Minimality of 53 and 101 is open.

The gain is **expressiveness**: complex conjugation becomes available while the operator stays binary. It does not
imply that calculations become faster or more accurate.

---

## November 2026 update — where to look

None of the November 2026 material has yet been reviewed by a human mathematician. Large language models were used
for derivations, verification code and translation; see the AI-use disclosure in `docs/PROJECT_SUMMARY.md`, section 8.

| Result | Status | Where |
|---|---|---|
| The published "no branch-cut crossing" claim for the + and × trees was wrong; exact formulas and interval certificates replace it | corrected, machine-certified on stated domains | report §1–15: [`FINDINGS_20261119_branch_safety_certificate.md`](FINDINGS_20261119_branch_safety_certificate.md); `certify_branch_safety.py`; `julia_check/` |
| A 9-symbol tree in {eml, eml★, 1} computes conj(z) on ℂ \ {0} (and at 0 in extended evaluation); 9 is minimal | exact proof + exact judge; minimality machine-certified | report §16; `exact_mirror_judge.py`, `minimality_certificate.py` |
| eml★ alone suffices: a 101-symbol tree using eml★ as its only gate computes conj(z) in strict evaluation on ℂ \ {0}; hence eml(x, y) = eml★(x, J(y)) for y ≠ 0, in 103 symbols | found by ChatGPT; exact judge (SymPy), two separately written implementations; domain argument checked in Lean (`lean/EmlStarMirrors.lean`); minimality open | report §17; standalone verifier [`star_only_mirror_101.py`](star_only_mirror_101.py), output `CONSOLE_20261120_star_only_mirror_101.txt` |
| NAND / EML double toolbox: the eml brick built from NAND gates, wall-free recipes (logarithm, addition), interval certificates | measured; certificates give 11 expected verdicts out of 11 on stated domains; not reviewed | [`double_toolbox/`](double_toolbox/README.md), output `double_toolbox/CONSOLE_certificates_20261120.txt` |

Reproduce (Python 3.12, `pip install -r requirements.txt`):

    python3 star_only_mirror_101.py            # 24 checks, exit code 0
    python3 -m pytest -q eml_toolkit test_certify_branch_safety.py test_allowed_branches.py double_toolbox
    python3 certify_branch_safety.py           # about 3 minutes
    python3 -m double_toolbox.certificates     # about 20 minutes

---

## Background

Odrzywołek (2026) showed that a single binary operator  
`eml(x, y) = exp(x) − ln(y)` together with the constant 1  
generates all classical elementary functions (continuous Sheffer basis).

**Structural limitation identified** (Theorem 2.1 / Corollary 2.2):  
no finite tree in {eml, 1, z}, with finite values, equals z̄, Re(z), Im(z) or |z|² on a nonempty open subset of ℂ.

The principal logarithm is not holomorphic, or even continuous, across its cut, so an eml tree need not be
holomorphic everywhere it is defined. The argument is local. Inside any open set where the tree is defined there is
a smaller open set where it is holomorphic: build the tree node by node, and at each logarithm the input is either
constant or, by the open mapping theorem, takes values off the cut, so one can shrink to an open set that avoids
the cut. But z̄ is not holomorphic on any open set, and Re(z), Im(z), |z|² are real-valued and nonconstant on every
open set, so they are not holomorphic there either. This concerns trees in eml alone, not trees that also use eml★.

---

## Contribution: eml★

```
eml★(x, y) = exp(x) − ln(ȳ)
```

A single conjugate on the second argument is sufficient to reach:

| Result | Depth | Status |
|---|---|---|
| **Cor. 2.2**: no tree in {eml, 1, z} equals Re, Im or conj on a nonempty open set | — | Proved for finite values, principal logarithm (local argument above) |
| **Th. 3.1**: z̄ = 1 − eml★(0, eml(z,1)) | relative 2 | Conditional: Im(z) ∈ [−π, π) |
| **Th. 3.2**: exact domain [−π, π) | — | Conditional; boundary −π proved via SymPy |
| **Th. 4.3**: A_K is uniformly dense in C(K, ℂ) | — | A_K is the unital complex algebra generated by continuous tree functions on compact K in the open strip. The earlier claim that the arithmetic trees avoid all branch-cut crossings is withdrawn (see correction below). |

---

## Arithmetic trees: correction (November 2026)

**What was claimed (May 2026) and is withdrawn.** That every composite tree "evaluates without
branch-cut crossings on K" (with the test "1000 random points: zero violations"). This claim is
false for the × tree: it computes ln(ln x), and ln x is a negative real for every real x in (0, 1),
so that logarithm is taken *on* the cut (a 2πi jump, measured). The old test only checked that the
final value was right, which it is. The accompanying assumption, a bound Im ∈ (−π, π] at every
intermediate node, is not refuted by this example, but it is not the relevant condition: it implies
neither the absence of crossings nor continuity. The May script `branch_safety_final.py` is kept
for the record (superseded).

**What is true (short proofs in `eml_star_branch_safety_lemma_proof.tex`, to be refereed).**

- **× tree:** with the principal branch, E_mul(x, y) = x·y for all nonzero x, y; no condition on
  imaginary parts. The value does not change when the branch of a logarithm *whose argument depends
  on x or y* is moved. This is **not** true of the logarithms of constants: taking ln 1 = 2πi in the
  root node alone shifts the result by exactly −2πi (`allowed_branches.py`).
- **+ tree:** with the principal branch, E_add(x, y) = x + ỹ, where ỹ is y reduced modulo 2πi to
  Im ∈ [−π, π). So E_add(x, y) = x + y exactly when Im y ∈ [−π, π); the condition is on y only.
  (E_add(x, iπ) = x − iπ.)
- **Two-doors rule (sufficient criterion):** a node whose logarithm crosses the cut is harmless when
  it is the *first* argument of its parent (the exponential erases the 2πi jump). In second position
  or at the root that mechanism is not available.
- Evaluation is extended, node by node, to ℂ ∪ {−∞, +∞}: ln 0 = −∞, exp(−∞) = 0, exp(+∞) = +∞
  (needed for the constant sub-trees and at x = 1).

**Computer-assisted certificates (interval arithmetic, two independent implementations).**

| Certificate | Python (`certify_branch_safety.py`, mpmath) | Julia (`julia_check/certify.jl`, IntervalArithmetic.jl) |
|---|---|---|
| × (original tree), x, y ∈ [0.1, 3] + i[−1, 1], minus the disc \|x − 1\| < 0.05 | 75 592 boxes, 22 784 absorbed crossings | identical |
| + on [−3, 3] + i[−3, 3] minus \|Re\|, \|Im\| < 0.1 | 2 056 boxes, 584 absorbed crossings | identical |
| × (with the absorption lemma), same domain | certified | certified |
| + (with the absorption lemma), full square including 0 | certified | certified |

Random-branch check (a random multiple of 2πi added to every logarithm with a variable argument;
logarithms of constants untouched; 4000 points, 80 digits):
× equals x·y to 6·10⁻⁷⁹; + equals x + y up to an integer multiple of 2πi.

Reproduce (each command prints six certificates — the four of the table, plus + on [0.1, 3] + i[−1, 1] and × with the
absorption lemma on [−3, 3] + i[−3, 3] minus |Re|, |Im| < 0.1 — and exits with a non-zero status if
one fails): `python3 certify_branch_safety.py` (about 3 minutes), `cd julia_check && julia --project=. certify.jl`.
Decimal bounds are rounded outward and the excluded disc is tested with guaranteed arithmetic.
Branch checks: `python3 wall_and_infinity.py`, `python3 allowed_branches.py`. Full report: `FINDINGS_20261119_branch_safety_certificate.md`.

> **Tree sizes.** The trees used and tested in this repository have RPN length 27 for + (13 eml
> nodes) and 41 for × (20 eml nodes). These lengths coincide with the "EML Compiler" column of
> Odrzywołek's Table 4. The + and × expressions of `branch_safety_final.py` were compared symbol by symbol with
> `eml_compiler_v4.py` of his SymbolicRegressionPackage at revision `c3d890ee844146b48bf951261ac5a3fc8a51bfae`:
> they are identical. The other scripts and the Zenodo archive were not compared.
> The "RPN-length 19 / 17" quoted earlier are the *direct-search* lengths of that table: shorter, different expressions, which were **not** the ones tested.

**Also corrected:** `eml_toolkit/core.py` returned wrong values for `E_sub`, `E_add`, `E_mul` and
`modulus_squared` (it computed exp(z) − Log(exp(z)), i.e. exp(z) − z inside the strip), and `eml_toolkit/test_suite.py` silently fell back to
its own definitions instead of testing it. Both are fixed; `eml_toolkit/test_core.py` now imports
`core.py` directly. Outside the strip −π ≤ Im z < π, the conjugation formula of Th. 3.1 returns z̄
reduced modulo 2πi (its real part is always exact).

---

## Choice by Use Case

- **Uniform symbolic regression (Sheffer)** → **{eml, eml★, 1}**  
  Homogeneous binary grammar `S → 1 | eml(S,S) | eml★(S,S)`.  
  Compatible with Odrzywołek's Rust/Mathematica engine without modification.

- **Physical observables without strip restriction** → **{eml, Re, 1}**  
  z̄ = 2 Re(z) − z, |z|² exact everywhere on ℂ.  
  Note: Re is a unary operator — breaks the uniform binary grammar.

> **November 2026 update.** The strip restriction belongs to the short formula of Th. 3.1, not to the basis
> {eml, eml★, 1} itself: a 9-symbol tree in that basis computes z̄ on ℂ \ {0}, and at 0 in extended evaluation
> (report §16). The uniform binary grammar therefore also reaches z̄ without strip restriction, with a longer
> tree and with z = 0 handled only in extended evaluation. Status: exact proof and exact judge, minimality
> machine-certified, not yet reviewed by a human mathematician. {eml, Re, 1} remains the shorter route when a
> unary operator is acceptable.

Both bases are valid. The choice depends on the intended application.

---

## Honest Caveats

- Im(z) ∈ [−π, π) is a condition on the **value** of z, not on its argument.
  For normalized plane waves (|ψ| = 1), it is automatically satisfied.
- Th. 4.3 is a density statement for the algebra A_K (pointwise sums, products,
  complex scalars). Whether single trees are themselves uniformly dense is a
  separate, open question. Exact representation of every element of A_K by one
  finite tree is impossible (countably many trees, uncountably many constants).
  The × and + formulas give sufficient conditions for combining two represented
  functions into one tree (nonzero factors; second summand in Im ∈ [−π, π)).
- The short proofs of the × and + formulas (November 2026) have been checked
  numerically and by interval certificates, but not yet by an external referee.
- The system is limited to elementary functions.

---

## Project Files

| File | Role |
|---|---|
| `eml_star_final.pdf` | Full paper (4 pages + Appendix A) |
| `branch_safety_final.py` | May 2026 point test of the + and × trees (checks final values only; superseded) |
| `certify_branch_safety.py`, `test_certify_branch_safety.py` | Interval-arithmetic certificate (two-doors rule) and its tests |
| `julia_check/certify.jl` | Independent Julia re-implementation of the certificate |
| `wall_and_infinity.py`, `mirror_and_wall.py`, `allowed_branches.py` | Branch checks of the ×, + and conjugation formulas (which logarithms may move) |
| `FINDINGS_20261119_branch_safety_certificate.md` | Full report of the November 2026 work (§1–15 correction, §16 nine-symbol mirror, §17 eml★ alone) |
| `exact_mirror_judge.py`, `global_mirror.py`, `mirror_minimality.py`, `minimality_certificate.py` | The 9-symbol mirror: exact judge, measurements, minimality certificate |
| `star_only_mirror_101.py` | Standalone SymPy verifier of the 101-symbol mirror in eml★ alone |
| `lean/EmlStarMirrors.lean` | Lean 4 certificate (Mathlib only): 101-symbol strict mirror, 53-symbol extended mirror, eml-only obstruction for conj, Re, Im. Checked with Lean 4.35.0; run `lake env lean` on it from a Mathlib project |
| `exhaustive_search_mirror.py`, `exhaustive_search_star_only.py`, `orthogonal_axis.py` | Heuristic exhaustive searches; script of report §8 |
| `double_toolbox/` | NAND / EML toolbox: eml brick in NAND gates, wall-free recipes, certificates (see its README) |
| `CONSOLE_*.txt`, `REPLAY_*.txt` | Recorded outputs of the scripts |
| `emlstar_engine.py` | Complete eml★ verification engine |
| `verify_theorem4.py` | Numerical verification of Theorem 4.3 |
| `eml_toolkit/core.py` | eml, eml★, arithmetic trees, conjugate_formula (corrected November 2026; tests in `test_core.py`) |
| `eml_toolkit/optimizer.py` | EGraphOptimizer (6 rewriting rules) |
| `eml_toolkit/eml_quantum.py` | Phase, geometric phase, self-testing |
| `eml_toolkit/examples_constants.py` | π/3, π/4, √2 via eml★ |
| `eml_toolkit/test_suite.py` | Complete test suite |
| `docs/PROJECT_SUMMARY.md` | Full project summary and theorem statuses |
| `reference/Odrzywolek_2603.21852v2.pdf` | Source paper (Odrzywołek 2026) |

---


---

## Implementation: OxiEML-Star

The symbolic-regression engine that puts eml★ to work is maintained
in a companion repository:

**→ https://github.com/antparis/oxieml-star**

While this repository holds the theory (operator definition,
Theorems 3.1 and 4.3, branch-safety analysis), OxiEML-Star provides
the computational pipeline: a PySR-based detector using the toolboxes
{eml, eml★} and {eml, Re}, an exact SymPy judge (`verify_exact.py`)
certifying the holomorphic / anti-holomorphic verdict via the
Wirtinger derivative ∂f/∂z̄, and a synthetic test battery with
judge-certified ground truth.

Software archive (Zenodo): all versions https://doi.org/10.5281/zenodo.20152988 — latest v0.4.0 (2026-05-18);
version of 2026-05-13: 10.5281/zenodo.20152989.

## License

MIT. Parts of `lean/EmlStarMirrors.lean` are adapted from Odrzywołek's
[SymbolicRegressionPackage](https://github.com/VA00/SymbolicRegressionPackage) (MIT, Copyright (c) 2016 VA00); the
file identifies them and reproduces the licence.

---

## Citation

```
Monnerot, A. (2026). eml★: Minimal Anti-Holomorphic Extension of the EML
Sheffer Operator. Extension of Odrzywołek (arXiv:2603.21852v2).
GitHub: https://github.com/antparis/eml_star
Zenodo: https://doi.org/10.5281/zenodo.20102448
```

The DOI above is the version of 2026-05-10. All versions: https://doi.org/10.5281/zenodo.20091022, which resolves to
the latest one (Version 8, 2026-05-20, retitled *Detecting anti-holomorphic dynamics via symbolic regression with the
eml★ operator*). No Zenodo version contains the November 2026 correction yet: for the withdrawn claim and the new
results, this repository is the reference.


## EML-WM — EML World Model (Prototype)

`jepa_real_baseline.py` and `jepa_eml_complex_v2.py` implement a minimal prototype of **EML-WM** (EML World Model) — a complex latent predictive architecture using eml★ and eml⁰ as exact mathematical primitives in the latent predictor.

EML-WM explores whether mathematically exact complex-domain operators improve latent space stability in predictive world models. This is an original architecture — distinct from existing implementations.
