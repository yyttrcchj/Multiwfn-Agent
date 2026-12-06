#!/usr/bin/env bash
# Build Multiwfn 2026.12.3 noGUI from source with GCC/gfortran.
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="${MULTIWFN_SRC:-$ROOT/Multiwfn_2026.12.3_src_Linux}"
BUILD="${MULTIWFN_BUILD:-$ROOT/build}"
JOBS="${JOBS:-$(getconf _NPROCESSORS_ONLN)}"
FC="${FC:-gfortran}"
CC="${CC:-gcc}"
BLAS_LIBS="${BLAS_LIBS:--L/home/dell/miniconda3/lib -lopenblas}"
BLAS_RPATH="${BLAS_RPATH:--Wl,-rpath,/home/dell/miniconda3/lib}"

command -v "$FC" >/dev/null || { echo "Missing Fortran compiler: $FC" >&2; exit 1; }
command -v "$CC" >/dev/null || { echo "Missing C compiler: $CC" >&2; exit 1; }
[[ -f "$SRC/Makefile" ]] || { echo "Missing source Makefile: $SRC/Makefile" >&2; exit 1; }

mkdir -p "$BUILD"
LOG="$BUILD/build.log"
{
  echo "Source: $SRC"
  echo "Started: $(date -Is)"
  "$FC" --version | head -n 1
  "$CC" --version | head -n 1
  echo "Command: make -C $SRC noGUI -j 1 FC=$FC CC=$CC LIB_base=$BLAS_LIBS $BLAS_RPATH $*"
} | tee "$LOG"

# Serialize object compilation: upstream modules have incomplete dependencies,
# so parallel gfortran builds can read partially written module files.
make -C "$SRC" noGUI -j 1 \
  SIMD=-msse3 FC="$FC" CC="$CC" LIB_base="$BLAS_LIBS $BLAS_RPATH" \
  OPT="-O2 -fopenmp -ffree-line-length-none -cpp -msse3 -frecursive -fno-protect-parens" \
  OPT1="-O1 -fopenmp -ffree-line-length-none -cpp -msse3 -frecursive -fno-protect-parens" \
  "$@" 2>&1 | tee -a "$LOG"

/usr/bin/install -m 0755 "$SRC/Multiwfn_noGUI" "$BUILD/Multiwfn_noGUI"
ls -l "$BUILD/Multiwfn_noGUI" | tee -a "$LOG"
echo "Built executable: $BUILD/Multiwfn_noGUI"
