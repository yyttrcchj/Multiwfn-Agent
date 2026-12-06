# Build notes

The Python wrapper is pure Python and does not require compilation. The tested distribution was built with Python 3.12.13 and setuptools.

## Python package

```bash
python -m pip install build
python -m build
```

The release wheel and sdist are provided in `build/dist/` and as GitHub Release assets.

## Optional native Multiwfn build

Multiwfn is a separate dependency and is not vendored in this repository. Obtain the official Multiwfn 2026.12.3 source and noGUI binary from <http://sobereva.com/multiwfn/> and comply with its terms.

`scripts/build_multiwfn.sh` documents the GCC/gfortran build used for local validation. `build/Multiwfn-gfortran.patch` and `build/pristine/Makefile.*` preserve the compatibility changes. The build serializes compilation because upstream module dependencies are incomplete under parallel gfortran builds.

Example:

```bash
MULTIWFN_SRC=/path/to/Multiwfn_2026.12.3_src_Linux \
MULTIWFN_BUILD="$PWD/build" \
BLAS_LIBS='-L/path/to/openblas/lib -lopenblas' \
BLAS_RPATH='-Wl,-rpath,/path/to/openblas/lib' \
bash scripts/build_multiwfn.sh
```

Choose compiler, BLAS and runtime paths appropriate for your machine. The script does not download software or submit jobs. `build/RELEASE_ENVIRONMENT.txt` records the original validation environment; it is provenance, not a portability guarantee.

The native executable hash from a clean rebuild matched the previously built executable in the authors' environment. This does not establish general equivalence between every compiled and vendor Multiwfn build.

## Citation

Using Multiwfn requires citing its main papers; see the repository README and `examples/Multiwfn_LICENSE.txt`.
