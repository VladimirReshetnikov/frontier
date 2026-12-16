# Exact Enumeration of Topologically Distinct Rectangular Dissections (OEIS A049021)

This archive contains the LaTeX source, compiled PDF, vector figure, and verification source code for the paper resolving OEIS A049021.

## Contents

- `paper.tex` — LaTeX source file
- `paper.pdf` — Compiled PDF paper
- `figures/n7_duplicate_pairs.pdf` — Vector illustration of n=7 duplicate incompressible gratings
- `src/rectangulation_enum.cpp` — C++17 exact enumerator for A181594/D4 and A342141/D4 (n = 1..10)
- `src/msl_grating_analysis.py` — Python 3 reproduction of the Mitchell-Steadman-Liggett (1976) grating algorithm and n=7 duplicate catalog

## Building and Running

Compile and run the C++17 enumerator (requires `g++` with C++17 support):
```bash
g++ -O3 -std=c++17 src/rectangulation_enum.cpp -o rectangulation_enum
./rectangulation_enum 10
```

Run the Python 3 MSL grating analysis (standard library only):
```bash
python3 src/msl_grating_analysis.py
```

Recompile the paper:
```bash
pdflatex paper.tex && pdflatex paper.tex
```
