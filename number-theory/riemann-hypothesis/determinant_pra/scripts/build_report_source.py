#!/usr/bin/env python3
"""Expand the authoring components into the self-contained delivered TeX."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def expand(source):
    def include(match):
        relative = Path(match.group(1))
        if not relative.suffix:
            relative = relative.with_suffix('.tex')
        return ('\n% Begin ' + str(relative) + '\n'
                + expand((ROOT / relative).read_text())
                + '\n% End ' + str(relative) + '\n')
    return re.sub(r'\\input\{([^}]+)\}', include, source)

if __name__ == '__main__':
    target = ROOT / 'determinant_pra_audit.tex'
    target.write_text(expand((ROOT / 'authoring_driver.tex').read_text()))
    print(f'Wrote {target.name}: {target.stat().st_size} bytes')
