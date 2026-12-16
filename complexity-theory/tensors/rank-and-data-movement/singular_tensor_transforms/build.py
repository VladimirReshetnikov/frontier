"""Build the included paper with Tectonic or a standard pdfLaTeX installation."""
from pathlib import Path
import shutil
import subprocess

root = Path(__file__).resolve().parent
source = "singular_tensor_transforms.tex"
if shutil.which("tectonic"):
    subprocess.run(["tectonic", "--keep-logs", source], cwd=root, check=True)
elif shutil.which("pdflatex"):
    for _ in range(2):
        subprocess.run(["pdflatex", "-interaction=nonstopmode",
                        "-halt-on-error", source], cwd=root, check=True)
else:
    raise SystemExit("Install Tectonic or a complete pdfLaTeX distribution.")

