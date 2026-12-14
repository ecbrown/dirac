option_with_print(ENABLE_AIM_WFX "Enable AIM wavefunction export (.wfx)" ON)

configure_file(
    ${PROJECT_SOURCE_DIR}/cmake/custom/aim_config.h.in
    ${PROJECT_BINARY_DIR}/aim_config.h
)

message(STATUS "AIM wavefunction export (ENABLE_AIM_WFX): ${ENABLE_AIM_WFX}")
