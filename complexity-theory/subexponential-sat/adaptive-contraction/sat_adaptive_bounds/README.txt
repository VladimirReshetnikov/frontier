The paper is report/report.pdf. Theorem 4.2 proves a sharp bound for balanced triangles. Sections 4–5 compare cached contractions and streamed flags.
Use README.md to find the code and data for studies 342, 344.

Component tests and examples

code/                    Standard-library finite mathematical checkers.
results/                 Normal and optimized verification outputs.
    python3 verify_manifest.py
    python3 run_checks.py
    python3 build_report.py

Compile report/report.tex from its containing directory with pdfLaTeX. Use three passes to resolve the cross-references.
