"""Run all new calculations, without invoking Lean or cloning either project."""
from pathlib import Path
import subprocess
import sys

def main():
    if not __debug__: raise RuntimeError("Please run with assertions enabled")
    for name in ("finite_checks","four_site","cm_pade","euler_seed","gram_transform"):
        print("==",name,"==",flush=True)
        subprocess.run([sys.executable, str(Path(__file__).with_name(name+".py"))],check=True)
    print("All new checks passed.")
if __name__=="__main__": main()
