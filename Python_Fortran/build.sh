#!/bin/bash
# build.sh - Compile the Riemann zeta Python extension via f2py
#
# Usage:   ./build.sh
#
# This produces _Riemann_zeta_python.cpython-*.so in the current directory.

#!/bin/bash
set -euo pipefail

SRCDIR="$(pwd)"

gfortran -O3 -fPIC -J"$SRCDIR" -c Riemann_zeta_module.f90 -o Riemann_zeta_module.o

echo "Building Python extension..."

if ! FC=gfortran python3 -m numpy.f2py -c \
    --backend meson \
    --f90flags="-O3 -I$SRCDIR" \
    -m _Riemann_zeta_python \
    Riemann_zeta_wrapper.f90 \
    "$SRCDIR/Riemann_zeta_module.o"; then
    echo ""
    echo "Build failed: _Riemann_zeta_python was not created."
    exit 1
fi

echo ""
echo "Build successful. Quick test:"

python3 -c "
from Riemann_zeta_python import Riemann_zeta, Riemann_zeta_prime
import numpy as np

# scalar test
f = Riemann_zeta(2.0)
print(f'  zeta(2)   = {f:.15f}  (expected {np.pi**2/6:.15f})')

# derivative test
f1, f2 = Riemann_zeta_prime(2.0)
print(f'  zeta(2)   = {f1:.15f}')
print(f\"  zeta\'(2)  = {f2:.15f}\")

# vector test
s = np.array([2, 4, 6], dtype=complex)
f = Riemann_zeta(s)
print(f'  zeta([2,4,6]) = {f}')
"
