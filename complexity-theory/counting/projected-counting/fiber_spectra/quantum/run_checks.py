"""Run the exact reference checks and optionally save their complete transcript."""

import argparse
from pathlib import Path
import platform
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='write the transcript to this file')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    scripts = ('verify_classical.py', 'verify_spectrum.py', 'verify_quantum.py',
               'algebra.py', 'verify_structured.py')
    transcript = [
        'Exact counting from multiplicity spectra: verification transcript',
        'Manuscript date: 2026-12-13',
        'Python: ' + platform.python_version(),
        'The fast external counting and contraction algorithms are not implemented.',
        'These tests check finite identities and reductions with exact arithmetic.',
        '',
    ]
    failed = []
    for script in scripts:
        result = subprocess.run([sys.executable, str(root / script)], cwd=root,
                                text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT)
        block = ['===== ' + script + ' =====', result.stdout.rstrip(),
                 'Exit status: ' + str(result.returncode), '']
        transcript.extend(block)
        print('\n'.join(block), flush=True)
        if result.returncode:
            failed.append(script)
    transcript.append('OVERALL: ' + ('FAIL: ' + ', '.join(failed) if failed else 'PASS'))
    text = '\n'.join(transcript) + '\n'
    if args.output:
        args.output.write_text(text, encoding='utf-8')
    print(transcript[-1])
    return int(bool(failed))


if __name__ == '__main__':
    raise SystemExit(main())
