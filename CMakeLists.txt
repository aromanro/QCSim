cmake_minimum_required(VERSION 3.10)
project(QCSim)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

if(MSVC)
    add_compile_options(/bigobj)
endif()

set(default_build_type "Release")
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose Release or Debug" FORCE)
endif()

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

set(SOURCES QCSim/QCSim.cpp 
            QCSim/Tests.cpp 
            QCSim/AdderTests.cpp
            QCSim/ErrorCorrectionTests.cpp
            QCSim/FFT.cpp
            QCSim/GatesTests.cpp
            QCSim/MeasurementsTests.cpp
            QCSim/ParadoxesTests.cpp
            QCSim/SimulationTests.cpp
            QCSim/GamesTests.cpp
            QCSim/DistributedTests.cpp
            QCSim/PhaseEstimationTests.cpp
            QCSim/TeleportationTests.cpp
            QCSim/DeutschJozsaTests.cpp
            QCSim/QMLTests.cpp
            QCSim/IsingTests.cpp
            QCSim/VQETests.cpp
            QCSim/MPSSimulatorTests.cpp
            QCSim/CliffordTests.cpp
            QCSim/PauliPropagatorTests.cpp
            QCSim/PathIntegralTests.cpp
            QCSim/MPOSimulatorTests.cpp
            QCSim/ExtStabilizerTests.cpp
            QCSim/DensityMatrixTests.cpp)

if (NOT DEFINED EIGEN5_INCLUDE_DIR)
	SET( EIGEN5_INCLUDE_DIR "$ENV{EIGEN5_INCLUDE_DIR}" )
	IF( NOT EIGEN5_INCLUDE_DIR )
		MESSAGE( FATAL_ERROR "Please set EIGEN5_INCLUDE_DIR env variable to the include directory of Eigen5")
	ENDIF()
ENDIF()

if (NOT DEFINED FFTW3_DIR)
	SET( FFTW3_DIR "$ENV{FFTW3_DIR}" )
	IF( NOT FFTW3_DIR )
		MESSAGE( FATAL_ERROR "Please set FFTW3_DIR env variable to the include directory of fftw3")
	ENDIF()
ENDIF()

if(APPLE)
    if(CMAKE_C_COMPILER_ID MATCHES "Clang")
      set(OpenMP_C "${CMAKE_C_COMPILER}")
      set(OpenMP_C_FLAGS "-fopenmp")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY omp)
    endif()
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
      set(OpenMP_CXX "${CMAKE_CXX_COMPILER}")
      set(OpenMP_CXX_FLAGS "-fopenmp")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY omp)
    endif()
endif()

find_package(OpenMP REQUIRED)

include(CheckCXXCompilerFlag)
function(enable_cxx_flag flag)
    string(FIND "${CMAKE_CXX_FLAGS}" "${flag}" flag_set)
    if(flag_set EQUAL -1)
        check_cxx_compiler_flag("${flag}" flag_supported)
        if(flag_supported)
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${flag}" PARENT_SCOPE)
        endif()
        unset(flag_supported CACHE)
    endif()
endfunction()

if(CMAKE_HOST_SYSTEM_PROCESSOR STREQUAL "x86_64" OR CMAKE_HOST_SYSTEM_PROCESSOR STREQUAL "amd64" OR CMAKE_HOST_SYSTEM_PROCESSOR STREQUAL "AMD64")
    if(UNIX OR APPLE)
        if (NOT CMAKE_OSX_ARCHITECTURES STREQUAL "arm64")
            set(SIMD_FLAGS -mavx2 -mfma)
            enable_cxx_flag("-mpopcnt")
        endif()
    elseif(MSVC)
	    set(SIMD_FLAGS /arch:AVX2)
    endif()
endif()

INCLUDE_DIRECTORIES ( QCSim "${EIGEN5_INCLUDE_DIR}" "${FFTW3_DIR}" )
LINK_DIRECTORIES (${FFTW3_DIR})
IF(WIN32)
    LINK_LIBRARIES(libfftw3-3)
ELSE()
    LINK_LIBRARIES(${FFTW3_DIR}/../lib/libfftw3.a ${FFTW3_DIR}/../lib/libfftw3_threads.a)
ENDIF()

add_executable (QCSim ${SOURCES})

option(QCSIM_USE_LAPACKE "Use double-precision LAPACKE for larger MPS and MPO bond decompositions" OFF)
if(QCSIM_USE_LAPACKE)
    find_path(QCSIM_LAPACKE_INCLUDE_DIR lapacke.h PATH_SUFFIXES openblas)
    find_library(QCSIM_LAPACKE_LIBRARY NAMES lapacke openblas libopenblas)
    if(NOT QCSIM_LAPACKE_INCLUDE_DIR OR NOT QCSIM_LAPACKE_LIBRARY)
        message(FATAL_ERROR "QCSIM_USE_LAPACKE requires lapacke.h and a library providing LAPACKE_zgesdd")
    endif()
    set(QCSIM_LAPACK_LIBRARIES "" CACHE STRING "Additional libraries required by a static LAPACKE installation")
    include(CheckCXXSourceCompiles)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_INCLUDES "${QCSIM_LAPACKE_INCLUDE_DIR}")
    set(CMAKE_REQUIRED_LIBRARIES "${QCSIM_LAPACKE_LIBRARY}" ${QCSIM_LAPACK_LIBRARIES})
    # Repeat the link probes if an installation was replaced in the same build tree.
    unset(QCSIM_HAS_LAPACKE_ZGESDD CACHE)
    check_cxx_source_compiles("
        #include <complex>
        #ifdef _MSC_VER
        #pragma warning(disable : 4190)
        #endif
        #ifndef lapack_complex_float
        #define lapack_complex_float std::complex<float>
        #endif
        #ifndef lapack_complex_double
        #define lapack_complex_double std::complex<double>
        #endif
        #include <lapacke.h>
        int main() { return LAPACKE_zgesdd(LAPACK_COL_MAJOR, 'N', 0, 0, nullptr, 1,
                                           nullptr, nullptr, 1, nullptr, 1); }" QCSIM_HAS_LAPACKE_ZGESDD)
    if(NOT QCSIM_HAS_LAPACKE_ZGESDD)
        message(FATAL_ERROR "Cannot compile and link LAPACKE_zgesdd with the supplied LAPACKE headers and libraries. Check QCSIM_LAPACKE_INCLUDE_DIR, QCSIM_LAPACKE_LIBRARY and QCSIM_LAPACK_LIBRARIES.")
    endif()
    target_compile_definitions(QCSim PRIVATE QCSIM_USE_LAPACKE)
    option(QCSIM_LAPACKE_SINGLE_THREADED "The supplied LAPACKE library is configured to use only one thread" OFF)
    if(QCSIM_LAPACKE_SINGLE_THREADED)
        target_compile_definitions(QCSim PRIVATE QCSIM_LAPACKE_SINGLE_THREADED)
    else()
        unset(QCSIM_LAPACKE_OPENBLAS CACHE)
        check_cxx_source_compiles("extern \"C\" int openblas_get_num_threads();
            int main() { return openblas_get_num_threads(); }" QCSIM_LAPACKE_OPENBLAS)
        if(QCSIM_LAPACKE_OPENBLAS)
            target_compile_definitions(QCSim PRIVATE QCSIM_LAPACKE_OPENBLAS)
        endif()
    endif()
    cmake_pop_check_state()
    target_include_directories(QCSim PRIVATE "${QCSIM_LAPACKE_INCLUDE_DIR}")
    target_link_libraries(QCSim PRIVATE "${QCSIM_LAPACKE_LIBRARY}" ${QCSIM_LAPACK_LIBRARIES})
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(QCSim PUBLIC OpenMP::OpenMP_CXX)
endif()

target_compile_options(QCSim PUBLIC ${SIMD_FLAGS})

include(CTest)
if(BUILD_TESTING)
    add_test(NAME statevector_simulator COMMAND QCSim 1)
    set_tests_properties(statevector_simulator PROPERTIES TIMEOUT 600)
    add_test(NAME mps_simulator COMMAND QCSim 2)
    set_tests_properties(mps_simulator PROPERTIES TIMEOUT 600)
    add_test(NAME mpo_simulator COMMAND QCSim 3)
    set_tests_properties(mpo_simulator PROPERTIES TIMEOUT 600)
    add_test(NAME clifford_simulator COMMAND QCSim 4)
    set_tests_properties(clifford_simulator PROPERTIES TIMEOUT 600)
    add_test(NAME pauli_propagator COMMAND QCSim 5)
    set_tests_properties(pauli_propagator PROPERTIES TIMEOUT 600)
    add_test(NAME path_integral_simulator COMMAND QCSim 6)
    set_tests_properties(path_integral_simulator PROPERTIES TIMEOUT 600)	
    add_test(NAME dm_simulator COMMAND QCSim 7)
    set_tests_properties(dm_simulator PROPERTIES TIMEOUT 600)	
	add_test(NAME extended_stabilizer COMMAND QCSim 8)
	set_tests_properties(extended_stabilizer PROPERTIES TIMEOUT 600)	
endif()
