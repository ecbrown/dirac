option_with_print(ENABLE_AIM_WFX "Enable AIM wavefunction export (.wfx)" ON)
option_with_print(ENABLE_AIM_H5 "Enable AIM HDF5 wavefunction export (.aim.h5 / .h5)" ON)
option_with_print(ENABLE_AIM_DIRECT "Enable direct in-memory libaim integration inside DIRAC (.AIM)" OFF)

if(ENABLE_HDF5 AND HDF5_FOUND AND ENABLE_AIM_H5)
    set(ENABLE_AIM_HDF5 ON)
else()
    set(ENABLE_AIM_HDF5 OFF)
endif()

configure_file(
    ${PROJECT_SOURCE_DIR}/cmake/custom/aim_config.h.in
    ${PROJECT_BINARY_DIR}/aim_config.h
)

message(STATUS "AIM wavefunction export (ENABLE_AIM_WFX): ${ENABLE_AIM_WFX}")
message(STATUS "AIM AIM HDF5 export (ENABLE_AIM_H5): ${ENABLE_AIM_H5} (backend: ${ENABLE_AIM_HDF5})")
message(STATUS "AIM direct integration (ENABLE_AIM_DIRECT): ${ENABLE_AIM_DIRECT}")
