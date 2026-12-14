include_directories(
   ${PROJECT_SOURCE_DIR}/src/include
   ${PROJECT_SOURCE_DIR}/src/prp  # local include files
   ${PROJECT_BINARY_DIR}          # aim_config.h
  )

if(ENABLE_AIM_DIRECT)
   include_directories(${PROJECT_SOURCE_DIR}/src/aim)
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
   dirac_rsp_utils.F90
   dirac_conmat_lao_utils.F90
   pga_wfx_export.F90
)

set(PRP_C_SOURCES)
if(ENABLE_AIM_DIRECT)
   list(APPEND FREE_PRP_FORTRAN_SOURCES aim_dirac_bridge.F90)
   set(PRP_C_SOURCES
      ${PROJECT_SOURCE_DIR}/src/aim/aim.c
      ${PROJECT_SOURCE_DIR}/src/aim/aim_host_basins.c
   )
   set_source_files_properties(${PROJECT_SOURCE_DIR}/src/aim/aim.c PROPERTIES
      COMPILE_DEFINITIONS "AIM_FORCE_INTERNAL_MATHLIB=1"
   )
   if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang|IntelLLVM")
      set_source_files_properties(${PRP_C_SOURCES} PROPERTIES
         COMPILE_FLAGS "${CMAKE_C_FLAGS} -std=c17 -Werror=vla"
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
add_dependencies(prp  relccsd)
add_dependencies(prp  esr)
if (ENABLE_PCMSOLVER)
    add_dependencies(prp  pcm_dirac)
endif()
