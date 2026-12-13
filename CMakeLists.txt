cmake_minimum_required(VERSION 3.10)
# Make Release the initial configuration for multi-config generators that use
# the first entry (e.g. Ninja Multi-Config). Preserve explicit selections.
get_property(qcsim_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(qcsim_multi_config AND NOT DEFINED CMAKE_CONFIGURATION_TYPES AND NOT DEFINED ENV{CMAKE_CONFIGURATION_TYPES})
    set(CMAKE_CONFIGURATION_TYPES "Release;Debug;RelWithDebInfo;MinSizeRel" CACHE STRING "Available configurations")
endif()
project(QCSim)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

if(NOT qcsim_multi_config AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()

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

INCLUDE_DIRECTORIES ( QCSim "${EIGEN5_INCLUDE_DIR}" "${FFTW3_DIR}" )
LINK_DIRECTORIES (${FFTW3_DIR})
IF(WIN32)
    LINK_LIBRARIES(libfftw3-3)
ELSE()
    LINK_LIBRARIES(${FFTW3_DIR}/../lib/libfftw3.a ${FFTW3_DIR}/../lib/libfftw3_threads.a)
ENDIF()

add_executable (QCSim ${SOURCES})
if(WIN32 AND EXISTS "${FFTW3_DIR}/libfftw3-3.dll")
    add_custom_command(TARGET QCSim POST_BUILD COMMAND "${CMAKE_COMMAND}" -E copy_if_different
        "${FFTW3_DIR}/libfftw3-3.dll" "$<TARGET_FILE_DIR:QCSim>" VERBATIM)
endif()

target_link_libraries(QCSim PRIVATE OpenMP::OpenMP_CXX)
if(MSVC)
    target_compile_options(QCSim PRIVATE /bigobj /W4 /fp:precise)
    # Match the Release configuration of the native Visual Studio project.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC" AND NOT DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION AND
       NOT DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE)
        set_property(TARGET QCSim PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
    endif()
else()
    target_compile_options(QCSim PRIVATE -Wall)
endif()

set(qcsim_arch "${CMAKE_SYSTEM_PROCESSOR}")
if(CMAKE_VS_PLATFORM_NAME)
    set(qcsim_arch "${CMAKE_VS_PLATFORM_NAME}")
elseif(MSVC AND CMAKE_CXX_COMPILER_ARCHITECTURE_ID)
    set(qcsim_arch "${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}")
elseif(APPLE AND CMAKE_OSX_ARCHITECTURES)
    set(qcsim_arch "${CMAKE_OSX_ARCHITECTURES}")
endif()
string(TOLOWER "${qcsim_arch}" qcsim_arch)
if(qcsim_arch MATCHES "^(x86_64|amd64|x64)$")
    if(MSVC)
        target_compile_options(QCSim PRIVATE /arch:AVX2)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(QCSim PRIVATE -mavx2 -mfma -mpopcnt)
    endif()
endif()

set(QCSIM_USE_LAPACKE AUTO CACHE STRING "Use LAPACKE for larger tensor bond SVDs: AUTO, ON (required), or OFF")
set_property(CACHE QCSIM_USE_LAPACKE PROPERTY TYPE STRING)
set_property(CACHE QCSIM_USE_LAPACKE PROPERTY STRINGS AUTO ON OFF)
string(TOUPPER "${QCSIM_USE_LAPACKE}" qcsim_lapacke_mode)
if(NOT qcsim_lapacke_mode MATCHES "^(AUTO|ON|OFF)$")
    message(FATAL_ERROR "QCSIM_USE_LAPACKE must be AUTO, ON or OFF")
endif()
if(NOT qcsim_lapacke_mode STREQUAL "OFF")
    set(QCSIM_LAPACKE_ROOT "" CACHE PATH "Installation prefix of LAPACKE or OpenBLAS")
    set(QCSIM_LAPACKE_LIBRARY "" CACHE FILEPATH "Override the LAPACKE library selected by automatic detection")
    set(QCSIM_LAPACK_LIBRARIES "" CACHE STRING "Additional LAPACK/BLAS libraries for a split or static installation")
    option(QCSIM_LAPACKE_SINGLE_THREADED "The supplied LAPACKE library is guaranteed to use only one thread" OFF)
    set(qcsim_lapacke_roots "${QCSIM_LAPACKE_ROOT}" "$ENV{QCSIM_LAPACKE_ROOT}" "${OpenBLAS_ROOT}" "$ENV{OpenBLAS_ROOT}")
    if(WIN32)
        # The Visual Studio solution's dependency layout keeps Eigen and OpenBLAS side by side.
        get_filename_component(qcsim_dependency_dir "${EIGEN5_INCLUDE_DIR}" DIRECTORY)
        list(APPEND qcsim_lapacke_roots "${qcsim_dependency_dir}/OpenBLAS" "$ENV{ProgramW6432}/OpenBLAS")
    endif()
    find_path(QCSIM_LAPACKE_INCLUDE_DIR lapacke.h HINTS ${qcsim_lapacke_roots}
              PATH_SUFFIXES include include/openblas openblas)
    if(QCSIM_LAPACKE_LIBRARY)
        set(qcsim_lapacke_candidates "${QCSIM_LAPACKE_LIBRARY}")
    else()
        # OpenBLAS may include LAPACKE. Distributions can also ship a separate liblapacke.
        find_library(QCSIM_OPENBLAS_LIBRARY NAMES openblas libopenblas HINTS ${qcsim_lapacke_roots} PATH_SUFFIXES lib lib64)
        find_library(QCSIM_NETLIB_LAPACKE_LIBRARY NAMES lapacke liblapacke HINTS ${qcsim_lapacke_roots} PATH_SUFFIXES lib lib64)
        set(qcsim_lapacke_candidates "${QCSIM_OPENBLAS_LIBRARY}" "${QCSIM_NETLIB_LAPACKE_LIBRARY}")
        mark_as_advanced(QCSIM_OPENBLAS_LIBRARY QCSIM_NETLIB_LAPACKE_LIBRARY)
    endif()

    include(CheckCXXSourceCompiles)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    set(CMAKE_REQUIRED_INCLUDES "${QCSIM_LAPACKE_INCLUDE_DIR}")
    set(qcsim_svd_probe "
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
                                           nullptr, nullptr, 1, nullptr, 1)
                          + LAPACKE_zheevd(LAPACK_COL_MAJOR, 'N', 'U', 0, nullptr, 1, nullptr)
                          + LAPACKE_zgeqrf(LAPACK_COL_MAJOR, 0, 0, nullptr, 1, nullptr)
                          + LAPACKE_zungqr(LAPACK_COL_MAJOR, 0, 0, 0, nullptr, 1, nullptr); }")
    foreach(qcsim_candidate IN LISTS qcsim_lapacke_candidates)
        if(qcsim_candidate AND QCSIM_LAPACKE_INCLUDE_DIR)
            set(CMAKE_REQUIRED_LIBRARIES "${qcsim_candidate}" ${QCSIM_LAPACK_LIBRARIES})
            # On Linux the distribution can package just the C interface in liblapacke.
            # Link the discovered OpenBLAS explicitly to expose its worker-count query.
            if(UNIX AND NOT QCSIM_LAPACKE_LIBRARY AND NOT QCSIM_LAPACK_LIBRARIES AND
               qcsim_candidate STREQUAL QCSIM_NETLIB_LAPACKE_LIBRARY AND QCSIM_OPENBLAS_LIBRARY)
                list(APPEND CMAKE_REQUIRED_LIBRARIES "${QCSIM_OPENBLAS_LIBRARY}")
                unset(QCSIM_HAS_SPLIT_LAPACKE CACHE)
                check_cxx_source_compiles("${qcsim_svd_probe}" QCSIM_HAS_SPLIT_LAPACKE)
                if(QCSIM_HAS_SPLIT_LAPACKE)
                    set(qcsim_lapacke_libraries ${CMAKE_REQUIRED_LIBRARIES})
                    break()
                endif()
                set(CMAKE_REQUIRED_LIBRARIES "${qcsim_candidate}")
            endif()
            unset(QCSIM_HAS_LAPACKE_ZGESDD CACHE)
            check_cxx_source_compiles("${qcsim_svd_probe}" QCSIM_HAS_LAPACKE_ZGESDD)
            if(QCSIM_HAS_LAPACKE_ZGESDD)
                set(qcsim_lapacke_libraries ${CMAKE_REQUIRED_LIBRARIES})
                break()
            endif()
        endif()
    endforeach()
    if(qcsim_lapacke_libraries)
        message(STATUS "QCSim tensor SVD: LAPACKE available (${qcsim_lapacke_libraries}) with runtime selection by matrix size and threading")
        target_compile_definitions(QCSim PRIVATE QCSIM_USE_LAPACKE)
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
        target_include_directories(QCSim PRIVATE "${QCSIM_LAPACKE_INCLUDE_DIR}")
        target_link_libraries(QCSim PRIVATE ${qcsim_lapacke_libraries})
        if(WIN32)
            # Some OpenBLAS packages ship libopenblas.dll with an import library
            # that records libopenblas.exp.dll. Stage the name the loader expects.
            foreach(qcsim_library IN LISTS qcsim_lapacke_libraries)
                if(EXISTS "${qcsim_library}")
                    file(STRINGS "${qcsim_library}" qcsim_dll_name LIMIT_COUNT 1
                         REGEX "^(lib)?([Oo]pen[Bb][Ll][Aa][Ss]|lapacke)[a-zA-Z0-9_.-]*[.][Dd][Ll][Ll]$")
                    if(qcsim_dll_name)
                        get_filename_component(qcsim_libdir "${qcsim_library}" DIRECTORY)
                        string(REPLACE ".exp.dll" ".dll" qcsim_package_name "${qcsim_dll_name}")
                        unset(qcsim_package_dll CACHE)
                        find_file(qcsim_package_dll NAMES "${qcsim_dll_name}" "${qcsim_package_name}"
                                  PATHS "${qcsim_libdir}" "${qcsim_libdir}/../bin" NO_DEFAULT_PATH)
                        if(qcsim_package_dll)
                            add_custom_command(TARGET QCSim POST_BUILD COMMAND "${CMAKE_COMMAND}" -E copy_if_different
                                "${qcsim_package_dll}" "$<TARGET_FILE_DIR:QCSim>/${qcsim_dll_name}" VERBATIM)
                        endif()
                    endif()
                endif()
            endforeach()
        endif()
    elseif(qcsim_lapacke_mode STREQUAL "ON")
        message(FATAL_ERROR "Cannot compile and link LAPACKE_zgesdd, LAPACKE_zheevd, LAPACKE_zgeqrf and LAPACKE_zungqr. Set QCSIM_LAPACKE_ROOT or supply QCSIM_LAPACKE_INCLUDE_DIR, QCSIM_LAPACKE_LIBRARY and any required QCSIM_LAPACK_LIBRARIES.")
    else()
        message(STATUS "QCSim tensor SVD: Eigen (usable LAPACKE not found)")
    endif()
    cmake_pop_check_state()
else()
    message(STATUS "QCSim tensor SVD: Eigen (LAPACKE disabled)")
endif()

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
