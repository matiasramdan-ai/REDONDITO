add_library(fftp_lib STATIC
  fftw_wrappers.h
  fprecision_mod.F90
  sphp_mod.F90
  fcgram_mod.f90
  sphp_sca.F90
  sphp_vec.F90
)

# Include directories
target_include_directories(fftp_lib PUBLIC
  ${CMAKE_SOURCE_DIR}/src/sphp
  ${CMAKE_BINARY_DIR}/src/sphp
)

# Make sure dependencies are satisfied
add_dependencies(fftp_lib timer_lib)

# Link libraries
target_link_libraries(fftp_lib PUBLIC project_mpi project_fft timer_lib)
