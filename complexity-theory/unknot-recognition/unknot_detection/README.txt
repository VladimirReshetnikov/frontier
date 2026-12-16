UNKNOT DETECTION: SOURCE AUDIT AND EXACT ALGORITHMIC PROPOSAL
Prepared 2 December 2026

START HERE
  unknot_detection_report.pdf   Full mathematical report with proofs and sources.
  unknot_detection_report.tex   Root LaTeX file; includes sections/*.tex.
  references.bib               Bibliography with primary sources.

MAIN CONCLUSION
  The proposed complete mathematical detector has 2^{O(c)} general bit time,
  with the sharper bound poly(c)(D+1)^{O(k)} for a checked k-meridian
  elimination plan of formal degree D. A safe candidate selector gives
  poly(c) * 2^{O(min(c, b log(c+2)))} in the supplied diagram's overarc
  count b. This is not a claim of general polynomial or quasipolynomial
  unknot recognition, nor a lower bound asserting exponential optimality.

  The attached manuscript's O(c^9) Reidemeister bound concerns sequence
  length. Its proof does not price discovery of its minimizing disc or
  best batch. The report treats faster announced/claimed algorithms
  separately and examines current 2026 sources.

CODE SCOPE
  code/unknot_checkpoint.py    Exact profiler, checked plan replay, and
                              integer sparse-polynomial formula compiler.
  code/vendor_fastunknot/     Attributed, pinned ProveIt helpers and the
                              existing two-meridian exact restricted solver.
  code/examples/              Ten repository fixtures.
  code/tests/                 Independent algebra and semantic tests.
  code/results/               Test log, corpus JSON/CSV, exact sample exports.

  No general real-feasibility solver is bundled or was run. A compiled
  formula is feasible exactly for KNOTTED input; exact UNSAT means UNKNOT.
  Compilation alone is not a general verdict. The checked one/two-seed
  cases have their own exact decisions. Limits and failed restricted
  searches are inconclusive.

REPRODUCE
  sh build_report.sh
  cd code
  python3 -m unittest discover -s tests -v
  python3 run_corpus.py
  python3 unknot_checkpoint.py profile examples/torus_3_5.json
  python3 unknot_checkpoint.py compile examples/trefoil.json --output results/demo
  python3 unknot_checkpoint.py two-seed examples/hard_unknot_8.json --uncapped

REQUIREMENTS
  Code: Python 3.10 or later; standard library only.
  PDF: latexmk, pdflatex, BibTeX, usual TeX packages.

PROVENANCE
  Repository: VladimirReshetnikov/ProveIt, Topology/UnknotRecognition
  Commit: 731087dd2fbe8113255902f55d74edf727347043
  evidence/source_manifest.json records reviewed sources.
  code/vendor_fastunknot/PROVENANCE.json identifies vendored source blobs.
  SHA256SUMS records the packaged deliverables.
  No changes have been pushed to the repository.
