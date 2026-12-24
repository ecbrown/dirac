add_library(input STATIC)

target_sources(input
  PRIVATE
    input_reader.F90
    input_reader_sections.F90
    parse_input.F90
  )

#target_link_libraries(input
#  PRIVATE
#    reladc
#    gp
#    dirac
#    dirac_main
#    visual
#    relccsd
#    grid
#    qcorr
#    caspt2
#  )

# dependencies, because input needs fortran modules compiled in the listed libraries
add_dependencies(input reladc rose rose_auxiliaries gp dirac dirac_main visual relccsd grid qcorr caspt2)
target_link_libraries(input PRIVATE caspt2 dirac gp grid mfsolver qcorr reladc rose rose_auxiliaries visual x2c xcint)
if(ENABLE_XAMFI)
  target_link_libraries(input PRIVATE x-amfi)
endif()

if(ENABLE_EXATENSOR)
#  target_link_libraries(input
#    PRIVATE
#      exacorr
#    )
  add_dependencies(input exacorr)
  target_link_libraries(input PRIVATE exacorr)
endif()

target_include_directories(input
  PRIVATE
    ${PROJECT_SOURCE_DIR}/src/include
  )


