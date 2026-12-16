#!/usr/bin/env python3
"""Build paper.pdf with pdfLaTeX, keeping temporary output in build/.

Normally this simply runs the installed pdflatex three times. A narrowly scoped
fallback supports a Debian TeX installation whose package files are present but
whose filename database and generated format are absent. It generates a private
format; it does not modify system TeX files or use the network.
"""
from pathlib import Path
import json
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / 'build'
BUILD.mkdir(exist_ok=True)


def run(args, cwd, env, log):
    result = subprocess.run(args, cwd=cwd, env=env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log.write_text(result.stdout)
    if result.returncode:
        print('\n'.join(result.stdout.splitlines()[-45:]))
        raise SystemExit(result.returncode)


def main():
    env = os.environ.copy()
    compiler = shutil.which('pdflatex')
    if not compiler:
        raise SystemExit('pdfLaTeX is required (TeX Live or MiKTeX with standard packages).')
    fmt = subprocess.run(['kpsewhich', 'pdflatex.fmt'], capture_output=True,
                         text=True).stdout.strip() if shutil.which('kpsewhich') else ''
    private_format = False
    ini = Path('/usr/share/texlive/texmf-dist/tex/latex/tex-ini-files/pdflatex.ini')
    if not fmt and ini.exists() and shutil.which('pdftex'):
        private_format = True
        env['TEXMF'] = '{/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}'
        runtime = BUILD / 'runtime'
        runtime.mkdir(exist_ok=True)
        fmt_path = runtime / 'pdflatex.fmt'
        if not fmt_path.exists():
            run(['pdftex', '-ini', '-etex', '-interaction=nonstopmode',
                 '-halt-on-error', '-jobname=pdflatex', str(ini)], runtime,
                env, BUILD / 'format-generation.log')
        setup = ''.join('\\pdfmapfile{+' + m + '.map}'
                        for m in ('lm', 'cm', 'cmextra', 'euler', 'symbols'))
        command = ['pdftex', '-fmt=' + str(fmt_path), '-jobname=paper',
                   '-interaction=nonstopmode', '-halt-on-error', setup + '\\input{paper.tex}']
    else:
        command = [compiler, '-interaction=nonstopmode', '-halt-on-error', 'paper.tex']
    for number in range(1, 4):
        run(command, ROOT, env, BUILD / f'compile-pass-{number}.log')
    log = (ROOT / 'paper.log').read_text(errors='replace')
    warnings = [line for line in log.splitlines()
                if 'Overfull' in line or 'undefined' in line or 'LaTeX Warning:' in line]
    summary = {'success': True, 'private_format_used': private_format,
               'passes': 3, 'pdf_bytes': (ROOT / 'paper.pdf').stat().st_size,
               'warnings': warnings}
    (ROOT / 'evidence' / 'build_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
