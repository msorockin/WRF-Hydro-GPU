add_subdirectory("surfex")

if (WRF_HYDRO_OPENMP_GPU STREQUAL "1")
        # nvfortran 25.9 miscompiles the very large Noah-MP device call
        # tree with -O2 (it produces SMC < SH2O).  -O1 is correct and
        # equally fast for the GPU column kernel.
        set(CMAKE_Fortran_FLAGS_RELEASE "-O1")
endif()

add_library(noahmp_phys STATIC
        module_sf_noahmpdrv.F
        module_sf_noahmp_glacier.F
        module_sf_noahmp_groundwater.F
        module_sf_noahmplsm.F
)

target_link_libraries(noahmp_phys snowcro crocus_surfex)
