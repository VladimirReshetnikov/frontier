# Effective auxiliary quadratic twist

This package accompanies the research report **An Effective Auxiliary Quadratic Twist: Explicit bounds, a rational certificate search, and the remaining iPRA proof obligations**.

## Main conclusion

The report proves an ordinary analytic quantitative selection theorem with explicit primitive recursive bounds D and B. It also specifies a bounded rational table search and an object-PRA certificate-transfer architecture. It does **not** contain a new checked Lean proof of uniform search success or of RH. The finite quadratic-family moment, finite detector/table bridge, and quantitative prime-supply derivations remain open in the inspected arithmetic codebase.

Repository snapshot: `VladimirReshetnikov/RH` at commit `161683ec208cf08df64e35d3e159e0d74dd7407f`. The ordinary Lean 4.35 reference and Lean 4.32 iPRA project were inspected separately. Neither was built or modified.

## Contents

| File | Role |
| --- | --- |
| `effective_twist_choice.pdf` | Complete report, proofs, precise rational row interface, availability assessment and source references. |
| `effective_twist_choice.tex` | Self-contained LaTeX source, including bibliography. |
| `claims_rows.md` | Proposed ledger rows, explicitly marked blueprint/open, plus the intended row formula. |
| `IPRA_SOURCE_INDEX.md` | Pinned source paths and relevant declarations/line locations. |
| `finite_theta_quadrature.md` | Explicit finite theta quadrature and rational elementary-function evaluator blueprint; no Lean proof claimed. |
| `schedule.py` | Exact symbolic schedule utility. It does not evaluate astronomical powers or select an actual prime. |
| `schedule_example.json` | Symbolic schedule for q=18480, a=23, beta=3/4 and H=1. |
| `finite_certificate.py` | Exact arithmetic checker and first passing prime for supplied rational polynomial tables. |
| `synthetic_examples.json`, `synthetic_result.json` | Artificial polynomial example and exact audit result; not L-function data. |
| `test_finite_certificate.py` | Meaningful tests of exact norm comparisons, derivatives, first-hit selection and input completeness. |
| `CERTIFICATE_DEMO.md` | Checker schema and integration details. |
| `validation.json` | Reproducible validation record and stated scope. |
| `build.sh` | Standard LaTeX build command. |
| `SHA256SUMS` | Integrity hashes for the package files, excluding this hash listing itself. |

## Run the exact finite demonstration

Python 3.10 or newer, standard library only:

```bash
python3 -m unittest -v test_finite_certificate.py
python3 finite_certificate.py synthetic_examples.json --output synthetic_result.json
python3 schedule.py --q 18480 --a 23 --beta 3/4 --height 1
```

The artificial example rejects d=7 and selects d=23. Its slots and polynomials are synthetic; these calculations do not establish any Dirichlet L-function margin, zero-density estimate or PRA theorem. See `CERTIFICATE_DEMO.md` for the distinction between exact node tests and the separate source, coverage and existence proofs.

The checker stores polynomial coefficients in ascending order. The repository's table representation requires a verified export adapter, including its coefficient convention, the physical shift s=z+anchor(J), character ordinals and split-stage shift.

## Build the report

Use a normal TeX Live installation with the packages named in the preamble and run:

```bash
bash build.sh
```

The source contains its own bibliography; no BibTeX step or network access is needed.

## Exact schedule

For the criterion's reduced class with 8 dividing q and a=7 modulo 8, let b=max(2,ceil(1/(beta-1/2))), h=ceil(H), k=18b. Then

```text
Ck = 36k(1+2k)^2
g = 8+5h^2
A0 = 12 Ck q^2 k
ell = q^4+q+2A0+g+50
W = 2^ell
T = (qW)^k
D = q^(2k-1) W^(2k)
R = (qW)^2
B_an = 2^(2q+g+1)(R+3)
B = 4 B_an
```

The ordinary theorem supplies all twisted L-function values with lower modulus 1/B_an. The table certificate tests the stronger-than-final margin 2/B at one fixed auxiliary net and reference stage. Existing object-level stage and spatial comparison lemmas then leave the final margin 1/B at every later guarded query.

The analytic proof uses the reference's bounded-coefficient theta pair expansion and mollifier identity, plus Bennett--Martin--O'Bryant--Rechnitzer's explicit arithmetic-progression prime theorem. The successful mathematical choice of D,B must not be confused with a completed PRA derivation of the bounded existence formula.
