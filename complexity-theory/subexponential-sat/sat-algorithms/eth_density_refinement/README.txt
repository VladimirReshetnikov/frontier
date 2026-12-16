The paper is report.pdf. Lemma 5.1 constructs polynomially many candidate rows. Corollary 7.1 gives randomized additive Max-SAT approximation. Study 319 covers the density theorem in the same paper.
Use README.md to find the code and data for studies 319, 325.
The example scripts include the entropy-search variant. Use check_parities.py for the constructive local code and polynomial parity sampler.

Component tests and examples

  checks/density_checks.py       Finite checks of the density argument
  checks/check_retuning.py       Exact Hermite multiplicity/precision checks
  checks/check_smith.py          Exact rational Cauchy-minor valuation checks
  results/*.json                Outputs from the delivered scripts
  python3 run_checks.py
  python3 build_report.py
  python3 fetch_sources.py --destination upstream

Compile report.tex from its containing directory with pdfLaTeX. Use three passes to resolve the cross-references.
