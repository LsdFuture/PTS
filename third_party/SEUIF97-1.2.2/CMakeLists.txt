add_library(seuif97_c STATIC
    src/common/boundaries.c
    src/common/property_pair.c
    src/common/region.c
    src/common/seuif97.c
    src/common/thermodynamic_process.c
    src/common/transport.c
    src/algo/polynomial.c
    src/algo/polynomial_solo.c
    src/algo/root.c
    src/r1/region1_T_phps.c
    src/r1/region1_gfe.c
    src/r1/region1_out.c
    src/r1/region1_pT.c
    src/r1/region1_pT_ext.c
    src/r1/region1_p_hs.c
    src/r1/region1_pair_ext.c
    src/r1/region1_solo_power.c
    src/r2/region2_T_ph.c
    src/r2/region2_T_ps.c
    src/r2/region2_gfe.c
    src/r2/region2_out.c
    src/r2/region2_pT.c
    src/r2/region2_pT_ext.c
    src/r2/region2_p_hs.c
    src/r2/region2_pair_ext.c
    src/r2/region2_solo_power.c
    src/r3/region3_Td.c
    src/r3/region3_Td_ext.c
    src/r3/region3_Tv_phps.c
    src/r3/region3_hfe.c
    src/r3/region3_out.c
    src/r3/region3_p_hs.c
    src/r3/region3_pair_ext.c
    src/r3/region3_solo_power.c
    src/r3/region3_v_pT.c
    src/r3/region3_v_pT_subregion_.c
    src/r4/region4_T_hs.c
    src/r4/region4_hxsx.c
    src/r4/region4_out.c
    src/r4/region4_pair_ext.c
    src/r4/region4_sat_pT.c
    src/r5/region5_gfe.c
    src/r5/region5_out.c
    src/r5/region5_pT.c
    src/r5/region5_pT_ext.c
    src/r5/region5_pair_ext.c
    src/r5/region5_ph_ps_hs.c
)

target_compile_features(seuif97_c PRIVATE c_std_11)
target_include_directories(seuif97_c
    PUBLIC src/common
    PRIVATE src/algo src/r1 src/r2 src/r3 src/r4 src/r5
)

if(MSVC)
    target_compile_options(seuif97_c PRIVATE /W3 /WX /utf-8)
    target_compile_definitions(seuif97_c PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
