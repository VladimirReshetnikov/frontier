# Counting lattice points by the scales of dual characters

The manuscript is in exact_lattice_count.pdf. The source is a single LaTeX file with embedded bibliography and a TikZ plot. No external figures or bibliography files are required.

## Build

Run the following command in this directory with Tectonic and access to its TeX packages.

    tectonic exact_lattice_count.tex

The PDF was built with Tectonic. The manuscript identifies which arguments draw on Kaiyi Zhang's supplied research manuscript. Its source archive is not needed for compilation.

## Reproduce the finite tests

Use Python 3.9 or later. Only the character and window tests require mpmath. All scripts run locally with no input files.

    python3 -m pip install mpmath==1.3.0
    python3 check_cones.py
    python3 check_characters.py
    python3 check_windows.py
    python3 check_shells.py

The saved output is in checks.txt. The cone and shell checks use exact rational arithmetic. The other two checks use high precision to test identities and error thresholds on finite examples. These programs do not implement the full large-dimension algorithm or constitute a formal proof. See Appendix D for the tested instances.
