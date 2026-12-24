include_directories(
   ${PROJECT_SOURCE_DIR}/src/include
   ${PROJECT_SOURCE_DIR}/src/prp  # local include files
   ${PROJECT_BINARY_DIR}          # aim_config.h
  )

if(ENABLE_AIM_DIRECT)
   include_directories(BEFORE "${AIM_AMALGAMATION_DIR}")
endif()

if (ENABLE_64BIT_INTEGERS AND ${CMAKE_SYSTEM_NAME} STREQUAL "AIX" AND CMAKE_Fortran_COMPILER_ID MATCHES XL)
   SET(CMAKE_Fortran_ARCHIVE_CREATE "<CMAKE_AR> -X64 cr <TARGET> <LINK_FLAGS> <OBJECTS>")
   message(STATUS "For libprp.a, objects mode set to 64 bit on IBM AIX with XL Fortran compiler")
endif()

set(FIXED_PRP_FORTRAN_SOURCES
   excprp.F
   mp2lag.F
   pamexp.F
   pamfck.F
   pamgrd.F
   pammag.F
   pamogrd.F
   pamprp.F
   pamrsp.F
   pamrvc.F
   pamset.F
   pamstex.F
   pamnqcc.F
   pamtpa.F
   pamxlr.F
   pamxpp.F
   rspmpg.F
   van_der_waals.F
   bed_tm.F
   bed_osc.F90
   # fix missing rmolgrd
#  ${PROJECT_SOURCE_DIR}/src/dirac/dirgrd.F
)


set(FREE_PRP_FORTRAN_SOURCES
   conf_parameters.F90
   london_helper.F90
   london_utils.F90
   london_direct.F90
   london_reorth.F90
   paminp.F90
   pamxqr.F90 
   pga_wfx_export.F90
)

set(PRP_C_SOURCES)
if(ENABLE_AIM_DIRECT)
   list(APPEND FREE_PRP_FORTRAN_SOURCES aim_dirac_bridge.F90)
   set(PRP_C_SOURCES
      "${AIM_AMALGAMATION_DIR}/aim.c"
      ${PROJECT_SOURCE_DIR}/src/aim/aim_host_basins.c
   )
   if(ENABLE_AIM_HDF5)
      set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY
         COMPILE_DEFINITIONS AIM_HAVE_HDF5=1)
   endif()
   if(BLAS_FOUND AND LAPACK_FOUND AND (MATH_LIBS OR MKL_FLAG) AND NOT ENABLE_BUILTIN_BLAS AND NOT ENABLE_BUILTIN_LAPACK)
      set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY
         COMPILE_DEFINITIONS AIM_HAVE_SYSTEM_BLAS_LAPACK=1)
      if(ENABLE_64BIT_INTEGERS)
         set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY COMPILE_DEFINITIONS AIM_BLAS_ILP64=1)
      else()
         set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY COMPILE_DEFINITIONS AIM_BLAS_LP64=1)
      endif()
      if(BLAS_TYPE STREQUAL "MKL")
         find_path(AIM_DIRAC_MKL_CBLAS_INCLUDE_DIR mkl_cblas.h
            HINTS ${BLAS_INCLUDE_DIRS} "$ENV{MKLROOT}" /opt/intel/oneapi/mkl/latest
            PATH_SUFFIXES include)
      endif()
      if(BLAS_TYPE STREQUAL "MKL" AND AIM_DIRAC_MKL_CBLAS_INCLUDE_DIR)
         include(CheckCSourceCompiles)
         include(CMakePushCheckState)
         cmake_push_check_state(RESET)
         set(CMAKE_REQUIRED_INCLUDES "${AIM_DIRAC_MKL_CBLAS_INCLUDE_DIR}")
         set(CMAKE_REQUIRED_LIBRARIES ${MATH_LIBS})
         if(ENABLE_64BIT_INTEGERS)
            set(CMAKE_REQUIRED_DEFINITIONS -DMKL_ILP64)
         endif()
         unset(AIM_DIRAC_HAS_MKL_BATCH CACHE)
         check_c_source_compiles("#include <mkl_cblas.h>
             int main(void) {
                 cblas_dgemm_batch(CblasRowMajor, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
                 return 0;
             }" AIM_DIRAC_HAS_MKL_BATCH)
         cmake_pop_check_state()
         if(AIM_DIRAC_HAS_MKL_BATCH)
            set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY
               INCLUDE_DIRECTORIES "${AIM_DIRAC_MKL_CBLAS_INCLUDE_DIR}")
            set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY
               COMPILE_DEFINITIONS AIM_HAVE_MKL=1 AIM_HAVE_CBLAS_DGEMM_BATCH=1)
            if(ENABLE_64BIT_INTEGERS)
               set_property(SOURCE "${AIM_AMALGAMATION_DIR}/aim.c" APPEND PROPERTY COMPILE_DEFINITIONS MKL_ILP64)
            endif()
         endif()
      endif()
   endif()
   if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang|IntelLLVM")
      set_source_files_properties(${PRP_C_SOURCES} PROPERTIES
         COMPILE_FLAGS "${CMAKE_C_FLAGS} -std=c17 -Werror=vla -Werror -ffp-contract=off"
      )
   endif()
endif()

if(CMAKE_Fortran_COMPILER_ID MATCHES XL)
    set_source_files_properties(${FREE_PRP_FORTRAN_SOURCES}  PROPERTIES COMPILE_FLAGS "-qfree=f90")
    set_source_files_properties(${FREE_PRP_FORTRAN_SOURCES_noruntimecheck}  PROPERTIES COMPILE_FLAGS "-qfree=f90")
    set_source_files_properties(${FIXED_PRP_FORTRAN_SOURCES} PROPERTIES COMPILE_FLAGS "-qfixed")
    set_source_files_properties(${FIXED_PRP_FORTRAN_SOURCES_noruntimecheck} PROPERTIES COMPILE_FLAGS "-qfixed")
endif()

# enable runtimechecking flags only to SELECTED source-files
if(ENABLE_RUNTIMECHECK)
    message(STATUS "runtime-check flags activated for the whole 'prp' module, without exceptions")
    set_source_files_properties(${FREE_PRP_FORTRAN_SOURCES}  PROPERTIES COMPILE_FLAGS ${CMAKE_Fortran_FLAGS_runtimecheck})
    set_source_files_properties(${FIXED_PRP_FORTRAN_SOURCES} PROPERTIES COMPILE_FLAGS ${CMAKE_Fortran_FLAGS_runtimecheck})
endif()

add_library(
    prp
    STATIC
    ${FREE_PRP_FORTRAN_SOURCES}
    ${FIXED_PRP_FORTRAN_SOURCES}
    ${PRP_C_SOURCES}
)

# deal with intermodule dependencies
add_dependencies(prp  gp)
add_dependencies(prp  dirac)
add_dependencies(prp  dirac_main)
add_dependencies(prp  krmc)
add_dependencies(prp  esr)
target_link_libraries(prp PRIVATE visual relccsd fde gp grid krmc matrix_operations xcint)
if(ENABLE_AIM_DIRECT AND ENABLE_AIM_HDF5)
    target_link_libraries(prp PRIVATE HDF5::HDF5)
endif()
if(ENABLE_EXATENSOR)
    target_link_libraries(prp PRIVATE exacorr)
endif()
if(ENABLE_PELIB)
    target_link_libraries(prp PRIVATE pelib_interface)
endif()
if (ENABLE_PCMSOLVER)
    add_dependencies(prp  pcm_dirac)
endif()
