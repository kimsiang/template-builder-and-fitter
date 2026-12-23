cmake_minimum_required(VERSION 3.16)
project(PulseFit VERSION 1.1.1 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
set(standalone OFF)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(standalone ON)
endif()
option(PULSEFIT_BUILD_EXAMPLE "Build the in-memory fitting example" ${standalone})
option(PULSEFIT_BUILD_TESTS "Build C++ tests" ${standalone})

add_library(PulseFit STATIC src/TemplateFitter.cpp src/PulseFinder.cpp
                           src/TemplateBuilder.cpp src/TemplateIO.cpp)
add_library(PulseFit::PulseFit ALIAS PulseFit)
target_compile_features(PulseFit PUBLIC cxx_std_17)
set_target_properties(PulseFit PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(PulseFit PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

if(PULSEFIT_BUILD_EXAMPLE)
    add_executable(pulsefit_example examples/fit.cpp)
    target_link_libraries(pulsefit_example PRIVATE PulseFit)
endif()

get_filename_component(repo "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
set(calibration "${repo}/pulsefit/data/masterSpline.csv")
if(PULSEFIT_BUILD_TESTS)
    include(CTest)
    if(BUILD_TESTING)
        foreach(test IN ITEMS core builder template_io regression finder)
            add_executable(test_${test} tests/test_${test}.cpp)
            target_link_libraries(test_${test} PRIVATE PulseFit)
        endforeach()
        add_test(NAME core COMMAND test_core)
        add_test(NAME automatic_finder COMMAND test_finder "${calibration}")
        add_test(NAME builder COMMAND test_builder)
        add_test(NAME template_io COMMAND test_template_io "${calibration}"
                 "${CMAKE_CURRENT_BINARY_DIR}/test_grid_tmp.csv")
        add_test(NAME seeded_reference COMMAND test_regression "${repo}")
        if(PULSEFIT_BUILD_EXAMPLE)
            add_test(NAME example COMMAND pulsefit_example "${calibration}")
        endif()
    endif()
endif()

set(PULSEFIT_DATA_DIR "${CMAKE_INSTALL_DATADIR}/PulseFit")
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/PulseFit")
install(TARGETS PulseFit EXPORT PulseFitTargets ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(FILES "${calibration}" DESTINATION "${PULSEFIT_DATA_DIR}")
install(EXPORT PulseFitTargets NAMESPACE PulseFit:: DESTINATION "${config_dir}")
configure_package_config_file(cmake/PulseFitConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfig.cmake"
    INSTALL_DESTINATION "${config_dir}" PATH_VARS PULSEFIT_DATA_DIR)
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfigVersion.cmake"
    COMPATIBILITY SameMajorVersion)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/PulseFitConfigVersion.cmake" DESTINATION "${config_dir}")
