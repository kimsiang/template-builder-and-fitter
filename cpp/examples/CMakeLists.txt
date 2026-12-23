cmake_minimum_required(VERSION 3.16)
project(MyPulseAnalysis LANGUAGES CXX)

find_package(PulseFit 1 CONFIG REQUIRED)
add_executable(my_fit fit.cpp)
target_link_libraries(my_fit PRIVATE PulseFit::PulseFit)
