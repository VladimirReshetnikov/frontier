#!/bin/sh
# Optional research experiment with a stronger target. Excluded from check.sh.
set -eu
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -f "$d/sym.sh" "$d/symmetric.cpp"; rmdir "$d"' EXIT
sed 's|^const I goal=(24985\*Q+9999)/10000;$|const I goal=5*Q/2;|' symmetric.cpp > "$d/symmetric.cpp"
grep -qF 'const I goal=5*Q/2;' "$d/symmetric.cpp"
cp sym.sh "$d/sym.sh"
SECOND_GRID=0 sh "$d/sym.sh" "${1:-7}"
