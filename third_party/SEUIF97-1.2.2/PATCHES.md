# PTS local patches to SEUIF97 1.2.2

The imported upstream tag is identified in `SOURCE.json`. PTS applies the following narrowly scoped source fixes:

- `src/r5/region5_pair_ext.c`: change accidental comparison `s1 == ...` to assignment. The original read an uninitialized value in the Region 5 `(T,s)->p` path.
- `src/r3/region3_v_pT_subregion_.c`: use the double-precision `pow` overload instead of narrowing to `powf` and back.
- `src/algo/algorithm.h`: make the two mutable `polynomial_solo` power work arrays thread-local. Upstream declared them as file-scope static arrays, so simultaneous property evaluations could overwrite one another and return invalid values.
- Remove unused local variables and return an integer literal from an integer function. These changes are behavior-neutral and allow MSVC `/W3 /WX` for the vendored C target.

Every functional patch is covered by rebuilding the vendor target with warnings as errors. PROPERTY-01 directly covers the SI adapter and IF97 Region 1/2 verification points, including repeated concurrent evaluations; broader upstream-region regression cases remain a later test-plan item.
