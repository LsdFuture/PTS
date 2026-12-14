# PTS integration notes for SuiteSparse 7.12.2

PTS does not patch the imported SuiteSparse component algorithms. The project applies these build-time choices:

- include only `SuiteSparse_config`, AMD, COLAMD, BTF, and KLU;
- build shared libraries only;
- disable CHOLMOD, BLAS, OpenMP, CUDA, Fortran-dependent features, and demos;
- let the upstream CMake configure step regenerate `SuiteSparse_config.h` for the active Windows build configuration.

The last operation changes the imported preconfigured header deterministically; algorithm source files remain identical to the official tag recorded in `SOURCE.json`.
