MANY FITTING ORIENTATIONS, NO CONTINUOUS MOTION
Research note prepared for Vladimir Reshetnikov, November 25, 2026

Main result
For every epsilon > 0, a fixed analytic nearly spherical convex solid can
fit in a smooth nearly spherical convex chamber in more than 1-epsilon
of all spatial orientations, while every continuous rigid motion keeping
it in the chamber is constant. Each fit has exactly six contact points.
The construction is exact and permits boundary contact. It does not assert
an insertion route through a closed wall or positive clearance.

Files
motionless_fit.pdf            Complete 11-page mathematical note
motionless_fit.tex            LaTeX source
construction_schematic.pdf   Vector figure used by the note
construction_schematic.png   Readable image version of the figure
make_figure.py               Rebuilds both versions of the figure
verify_algebra.py            Exact symbolic checks of selected identities
algebra_check.txt            Output of those checks

Rebuild
python3 verify_algebra.py
python3 make_figure.py
pdflatex motionless_fit.tex
pdflatex motionless_fit.tex

Requirements: a normally configured LaTeX distribution; Python with
NumPy, Matplotlib, and SymPy. The symbolic checks use exact arithmetic.

Scope and status
The report supplies a full mathematical proof and precise limitations.
It includes a flat-to-every-order rotational error estimate, an analytic
obstruction theorem, and a planar version using an ordinary ellipse.
No proof-assistant verification is claimed. The symbolic script checks
algebra only. The diagram depicts finite approximations and is not proof.

The result is proposed as a candidate original contribution. Targeted
searches found nearby primary literature but no exact predecessor.
Historical novelty is not certified. Consult the report's references
and novelty assessment before making a publication or priority claim.
