# randomField: builds the library (libRF.a), "randomField" and "statistics".
# Works alone or inside SEM (add_subdirectory). See README.md.
cmake_minimum_required(VERSION 3.12)
project(randomField LANGUAGES C Fortran)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()
option(RF_LOG "Write one log file per MPI process (MAKELOG)" OFF)

# ---- Dependencies ----------------------------------------------------------
# macOS: look in Homebrew first, otherwise an Anaconda in the PATH provides an
# MPI/HDF5 whose Fortran modules do not match Homebrew's gfortran.
if(APPLE)
  find_program(BREW brew)
  if(BREW)
    execute_process(COMMAND ${BREW} --prefix OUTPUT_VARIABLE BREW_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    list(APPEND CMAKE_PREFIX_PATH ${BREW_PREFIX})
  endif()
endif()

find_package(MPI REQUIRED COMPONENTS Fortran)
if(APPLE)
  # Open MPI's -flat_namespace breaks linking with Homebrew's HDF5.
  set_property(TARGET MPI::MPI_Fortran PROPERTY INTERFACE_LINK_OPTIONS "")
endif()

# Clusters: "module load" announces the libraries through environment variables
# whose names change from site to site, so the usual ones are all accepted.
if(NOT HDF5_ROOT AND NOT DEFINED ENV{HDF5_ROOT})
  foreach(var PHDF5_ROOT HDF5_HOME HDF5_BASE EBROOTHDF5)
    if(DEFINED ENV{${var}})
      set(HDF5_ROOT $ENV{${var}})
      break()
    endif()
  endforeach()
endif()
if(NOT DEFINED HDF5_PREFER_PARALLEL)
  set(HDF5_PREFER_PARALLEL ON)
endif()
find_package(HDF5 REQUIRED COMPONENTS Fortran)

set(FFTW3_HINTS ${FFTW3_ROOT} ENV FFTW3_ROOT ENV FFTW_ROOT ENV FFTW3_HOME ENV FFTW_HOME
    ENV FFTW3_DIR ENV FFTW_DIR ENV FFTW_BASE ENV EBROOTFFTWMPI ENV EBROOTFFTW)
find_path(FFTW3_INCLUDE_DIR fftw3-mpi.f03 HINTS ${FFTW3_HINTS}
  PATHS ENV CPATH ENV C_INCLUDE_PATH ENV FFTW_INC PATH_SUFFIXES include)
foreach(lib fftw3 fftw3_mpi)
  string(TOUPPER ${lib}_LIBRARY var)
  find_library(${var} ${lib} HINTS ${FFTW3_HINTS}
    PATHS ENV LIBRARY_PATH ENV LD_LIBRARY_PATH PATH_SUFFIXES lib lib64)
endforeach()
if(NOT FFTW3_INCLUDE_DIR OR NOT FFTW3_LIBRARY OR NOT FFTW3_MPI_LIBRARY)
  message(FATAL_ERROR "FFTW3 with MPI support not found (fftw3-mpi.f03, libfftw3, libfftw3_mpi). "
    "Load its module or pass -DFFTW3_ROOT=/path/to/fftw3")
endif()

# Parallel or serial HDF5? Decided by linking, not by what the package declares.
include(CheckFortranSourceCompiles)
set(CMAKE_REQUIRED_INCLUDES ${HDF5_Fortran_INCLUDE_DIRS} ${HDF5_INCLUDE_DIRS})
set(CMAKE_REQUIRED_LIBRARIES ${HDF5_Fortran_LIBRARIES} MPI::MPI_Fortran)
check_fortran_source_compiles("
      program t
      use mpi
      use hdf5
      integer(HID_T) :: p
      integer :: e
      call h5pset_fapl_mpio_f(p, MPI_COMM_WORLD, MPI_INFO_NULL, e)
      end program t" RF_HDF5_PARALLEL SRC_EXT f90)
unset(CMAKE_REQUIRED_INCLUDES)
unset(CMAKE_REQUIRED_LIBRARIES)
if(RF_HDF5_PARALLEL)
  message(STATUS "randomField: parallel HDF5, collective writing")
else()
  message(STATUS "randomField: serial HDF5, MPI processes write in turns")
  if(HDF5_IS_PARALLEL)
    message(WARNING "This HDF5 declares itself parallel, but a parallel test program did not link. "
      "Was it built with the same compiler and MPI? See CMakeFiles/CMakeError.log or CMakeConfigureLog.yaml")
  endif()
endif()

# ---- Library ---------------------------------------------------------------
file(GLOB RF_SRC CONFIGURE_DEPENDS
  ${PROJECT_SOURCE_DIR}/SRC_LIB/*.f90 ${PROJECT_SOURCE_DIR}/BLAS/*.f90
  ${PROJECT_SOURCE_DIR}/RANDLIB/*.f90 ${PROJECT_SOURCE_DIR}/dcdflib/src/*.f)
add_library(RF STATIC ${RF_SRC})
set_target_properties(RF PROPERTIES Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/modules)
target_include_directories(RF PUBLIC ${PROJECT_BINARY_DIR}/modules
  ${HDF5_Fortran_INCLUDE_DIRS} ${HDF5_INCLUDE_DIRS})
# FFTW after HDF5: its include directory may be a shared prefix holding another hdf5.mod
add_library(RF_FFTW INTERFACE)
target_include_directories(RF_FFTW INTERFACE ${FFTW3_INCLUDE_DIR})
target_link_libraries(RF_FFTW INTERFACE ${FFTW3_MPI_LIBRARY} ${FFTW3_LIBRARY})
target_link_libraries(RF PUBLIC ${HDF5_Fortran_LIBRARIES} RF_FFTW MPI::MPI_Fortran)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(RF PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-cpp> $<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-none>)
  if(NOT CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 10)
    # MPICH / Intel MPI: "use mpi" without interfaces for every buffer type
    target_compile_options(RF PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fallow-argument-mismatch>)
  endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
  target_compile_options(RF PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fpp>)
endif()
if(RF_LOG)
  target_compile_definitions(RF PUBLIC MAKELOG)
endif()
if(NOT RF_HDF5_PARALLEL)
  target_compile_definitions(RF PUBLIC RF_SERIAL_HDF5)
endif()

# ---- Executables -----------------------------------------------------------
add_executable(randomField ${PROJECT_SOURCE_DIR}/SRC_EXE/main_RandomField.f90)
add_executable(statistics ${PROJECT_SOURCE_DIR}/SRC_EXE/main_Stat.f90)
target_link_libraries(randomField PRIVATE RF)
target_link_libraries(statistics PRIVATE RF)
# Keep the path of the module libraries in the installed executables
set_target_properties(randomField statistics PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
install(TARGETS randomField statistics DESTINATION bin)

# ---- Tests (only when built alone) -----------------------------------------
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  enable_testing()
  add_executable(test_all_correlations tests/test_all_correlations.f90)
  target_link_libraries(test_all_correlations PRIVATE RF)
  add_test(NAME correlation_models COMMAND test_all_correlations)
  # The program always returns 0: judge by its final message
  set_tests_properties(correlation_models PROPERTIES PASS_REGULAR_EXPRESSION "ALL CORRELATION SUITE TESTS PASSED")

  add_executable(check_field tests/check_field.f90)
  target_link_libraries(check_field PRIVATE RF)
  foreach(np 1 3)
    add_test(NAME example_np${np} COMMAND ${CMAKE_COMMAND}
      -DMPIEXEC=${MPIEXEC_EXECUTABLE} -DNPFLAG=${MPIEXEC_NUMPROC_FLAG} -DNP=${np}
      -DEXE=$<TARGET_FILE:randomField> -DCHECK=$<TARGET_FILE:check_field>
      -DSTAT=$<TARGET_FILE:statistics>
      -DINPUTS=${PROJECT_SOURCE_DIR}/tests/example -DWORK=${PROJECT_BINARY_DIR}/example_np${np}
      -P ${PROJECT_SOURCE_DIR}/tests/run_example.cmake)
  endforeach()
  # One block (nFields 1 1 1): the processes share the same FFT and must give the same field
  add_test(NAME same_field_np1_np3 COMMAND check_field
    ${PROJECT_BINARY_DIR}/example_np1/results/h5/example.h5
    ${PROJECT_BINARY_DIR}/example_np3/results/h5/example.h5)
  set_tests_properties(same_field_np1_np3 PROPERTIES DEPENDS "example_np1;example_np3")

  add_executable(check_models tests/check_models.f90)
  target_link_libraries(check_models PRIVATE RF)
  foreach(nd 2 3)
    add_test(NAME all_models_${nd}d COMMAND ${CMAKE_COMMAND}
      -DMPIEXEC=${MPIEXEC_EXECUTABLE} -DNPFLAG=${MPIEXEC_NUMPROC_FLAG} -DNP=1
      -DEXE=$<TARGET_FILE:randomField> -DCHECK=$<TARGET_FILE:check_models>
      -DSTAT=$<TARGET_FILE:statistics>
      -DNDIM=${nd} -DWORK=${PROJECT_BINARY_DIR}/all_models_${nd}d
      -P ${PROJECT_SOURCE_DIR}/tests/run_models.cmake)
  endforeach()
endif()
