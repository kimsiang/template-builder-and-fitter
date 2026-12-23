cmake_minimum_required(VERSION 3.16)
project(PulseFit VERSION 1.1.1 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
set(standalone OFF)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(standalone ON)
endif()
option(PULSEFIT_BUILD_CLI "Build the two command-line programs" ${standalone})
option(PULSEFIT_BUILD_EXAMPLE "Build the in-memory example and tutorial waveform generator" ${standalone})
option(PULSEFIT_BUILD_TESTS "Build C++ tests" ${standalone})
option(PULSEFIT_PYTHON_TESTS "Also run cross-language checks with Python 3.10+" OFF)
option(PULSEFIT_USE_EIGEN "Vectorize fitter waveform arithmetic with Eigen headers" OFF)

add_library(PulseFit STATIC src/TemplateFitter.cpp src/PulseFinder.cpp
                           src/TemplateBuilder.cpp src/TemplateIO.cpp)
add_library(PulseFit::PulseFit ALIAS PulseFit)
target_compile_features(PulseFit PUBLIC cxx_std_17)
set_target_properties(PulseFit PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(PulseFit PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

if(PULSEFIT_USE_EIGEN)
    # Eigen is header-only and confined to the fitter implementation. Do not
    # export an Eigen target or an include path to installed library consumers.
    if(NOT EIGEN3_INCLUDE_DIR AND NOT TARGET Eigen3::Eigen)
        find_package(Eigen3 QUIET CONFIG)
    endif()
    if(TARGET Eigen3::Eigen AND NOT EIGEN3_INCLUDE_DIR)
        target_link_libraries(PulseFit PRIVATE "$<BUILD_INTERFACE:Eigen3::Eigen>")
    else()
        find_path(EIGEN3_INCLUDE_DIR Eigen/Core PATH_SUFFIXES eigen3)
        if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Core")
            message(FATAL_ERROR "PULSEFIT_USE_EIGEN=ON requires Eigen headers. Install Eigen or set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core.")
        endif()
        target_include_directories(PulseFit SYSTEM PRIVATE "${EIGEN3_INCLUDE_DIR}")
    endif()
    target_compile_definitions(PulseFit PRIVATE PULSEFIT_USE_EIGEN=1)
    message(STATUS "PulseFit waveform arithmetic: Eigen")
else()
    message(STATUS "PulseFit waveform arithmetic: standard C++")
endif()

if(standalone)
    add_executable(fit_benchmark EXCLUDE_FROM_ALL benchmarks/fit.cpp)
    target_link_libraries(fit_benchmark PRIVATE PulseFit)

    if(PULSEFIT_USE_EIGEN)
        add_executable(pulsefit_replay EXCLUDE_FROM_ALL benchmarks/replay.cpp)
        target_link_libraries(pulsefit_replay PRIVATE PulseFit)
        if(TARGET Eigen3::Eigen AND NOT EIGEN3_INCLUDE_DIR)
            target_link_libraries(pulsefit_replay PRIVATE Eigen3::Eigen)
        else()
            target_include_directories(pulsefit_replay SYSTEM PRIVATE "${EIGEN3_INCLUDE_DIR}")
        endif()
        target_compile_definitions(pulsefit_replay PRIVATE
            PULSEFIT_VERSION="${PROJECT_VERSION}"
            PULSEFIT_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
            PULSEFIT_CONFIGURATION="$<CONFIG>")
    endif()
endif()

if(PULSEFIT_BUILD_CLI)
    add_executable(pulsefit-cpp cli/main.cpp)
    add_executable(templateBuilder-cpp cli/build.cpp)
    target_link_libraries(pulsefit-cpp PRIVATE PulseFit)
    target_link_libraries(templateBuilder-cpp PRIVATE PulseFit)
    install(TARGETS pulsefit-cpp templateBuilder-cpp RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
if(PULSEFIT_BUILD_EXAMPLE)
    add_executable(pulsefit_example examples/fit.cpp)
    target_link_libraries(pulsefit_example PRIVATE PulseFit)
    add_executable(pulsefit_demo_data examples/make_demo.cpp)
    target_compile_features(pulsefit_demo_data PRIVATE cxx_std_17)
endif()

get_filename_component(repo "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
set(calibration "${repo}/data/templates/masterSpline.csv")
if(PULSEFIT_PYTHON_TESTS AND NOT (PULSEFIT_BUILD_CLI AND PULSEFIT_BUILD_TESTS))
    message(FATAL_ERROR "The interoperability tests require the CLI and C++ tests")
endif()
if(PULSEFIT_BUILD_TESTS)
    include(CTest)
    if(BUILD_TESTING)
        set(test_names core builder)
        if(EXISTS "${calibration}")
            list(APPEND test_names template_io regression finder)
        endif()
        foreach(test IN LISTS test_names)
            add_executable(test_${test} tests/test_${test}.cpp)
            target_link_libraries(test_${test} PRIVATE PulseFit)
        endforeach()
        add_test(NAME core COMMAND test_core)
        add_test(NAME builder COMMAND test_builder)
        if(PULSEFIT_BUILD_CLI AND PULSEFIT_BUILD_EXAMPLE)
            add_test(NAME first_run COMMAND "${CMAKE_COMMAND}"
                     "-DGENERATOR=$<TARGET_FILE:pulsefit_demo_data>"
                     "-DBUILDER=$<TARGET_FILE:templateBuilder-cpp>"
                     "-DFITTER=$<TARGET_FILE:pulsefit-cpp>"
                     "-DWORK=${CMAKE_CURRENT_BINARY_DIR}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_first_run.cmake")
        endif()
        if(EXISTS "${calibration}")
            add_test(NAME automatic_finder COMMAND test_finder "${calibration}")
            add_test(NAME template_io COMMAND test_template_io "${calibration}"
                     "${CMAKE_CURRENT_BINARY_DIR}/test_grid_tmp.csv")
            add_test(NAME seeded_reference COMMAND test_regression "${repo}")
            if(PULSEFIT_BUILD_EXAMPLE)
                add_test(NAME example COMMAND pulsefit_example "${calibration}")
            endif()
            if(PULSEFIT_BUILD_CLI)
                add_test(NAME cli_overlap COMMAND pulsefit-cpp --template "${calibration}"
                         "${repo}/data/traces/overlap.csv")
                set_tests_properties(cli_overlap PROPERTIES PASS_REGULAR_EXPRESSION "28[.]252[0-9]*, 33[.]642")
                if(PULSEFIT_PYTHON_TESTS)
                    find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
                    add_test(NAME cli_contract COMMAND "${Python3_EXECUTABLE}" -BS
                             "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli.py" "$<TARGET_FILE:pulsefit-cpp>")
                    add_test(NAME exchange_templates COMMAND "${Python3_EXECUTABLE}" -BS
                             "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_interop.py"
                             "$<TARGET_FILE:templateBuilder-cpp>" "$<TARGET_FILE:pulsefit-cpp>")
                endif()
            endif()
        elseif(PULSEFIT_PYTHON_TESTS)
            message(FATAL_ERROR "Run interoperability tests from the full repository")
        else()
            message(STATUS "Building C++ sources alone. Skipping checks that need repository data.")
        endif()
    endif()
endif()

set(PULSEFIT_DATA_DIR "${CMAKE_INSTALL_DATADIR}/PulseFit")
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/PulseFit")
install(TARGETS PulseFit EXPORT PulseFitTargets ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(DIRECTORY DESTINATION "${PULSEFIT_DATA_DIR}")
if(EXISTS "${calibration}")
    install(FILES "${calibration}" DESTINATION "${PULSEFIT_DATA_DIR}")
endif()
install(EXPORT PulseFitTargets NAMESPACE PulseFit:: DESTINATION "${config_dir}")
configure_package_config_file(cmake/PulseFitConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfig.cmake"
    INSTALL_DESTINATION "${config_dir}" PATH_VARS PULSEFIT_DATA_DIR)
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfigVersion.cmake"
    COMPATIBILITY SameMajorVersion)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfigVersion.cmake" DESTINATION "${config_dir}")
