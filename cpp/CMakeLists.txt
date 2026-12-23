cmake_minimum_required(VERSION 3.16)
project(PulseFitReference LANGUAGES CXX)

# Build the two parts that can run outside art. Leave the historical CMake
# files and the experiment-specific modules under original/ unchanged.
find_package(ROOT CONFIG REQUIRED COMPONENTS Core Hist RIO Tree Graf)
find_package(Eigen3 3.3 QUIET CONFIG)
if(NOT TARGET Eigen3::Eigen)
    find_path(EIGEN3_INCLUDE_DIR Eigen/Dense PATH_SUFFIXES eigen3)
    if(NOT EIGEN3_INCLUDE_DIR)
        message(FATAL_ERROR "Install Eigen3 or set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Dense.")
    endif()
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
endif()

set(fitter_dir original/template_fitter/src)
add_library(original_fitter STATIC ${fitter_dir}/TemplateFitter.cxx)
target_include_directories(original_fitter PUBLIC ${fitter_dir})
target_link_libraries(original_fitter PUBLIC Eigen3::Eigen ROOT::Core ROOT::Hist)
target_compile_features(original_fitter PUBLIC cxx_std_17)

# The builder requires a separate waveform TTree. Never run it on the spline file.
add_executable(original_builder EXCLUDE_FROM_ALL original/template_builder/template_builder.cxx)
target_link_libraries(original_builder PRIVATE ROOT::Core ROOT::Hist ROOT::RIO ROOT::Tree ROOT::Graf)
target_compile_features(original_builder PRIVATE cxx_std_17)

include(CTest)
if(BUILD_TESTING)
    add_executable(check_fit tests/check_fit.cpp)
    target_link_libraries(check_fit PRIVATE original_fitter ROOT::RIO)
    get_filename_component(repo "${CMAKE_CURRENT_SOURCE_DIR}/.." ABSOLUTE)
    foreach(trace IN ITEMS positive negative overlap gapped)
        add_test(NAME original_${trace} COMMAND check_fit
                 "${repo}/examples/fitTemplate.root"
                 "${repo}/examples/traces/${trace}.csv"
                 "${repo}/tests/reference/${trace}.txt")
    endforeach()
endif()
