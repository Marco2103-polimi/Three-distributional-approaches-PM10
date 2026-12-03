cmake_minimum_required(VERSION 3.14)

project(pm10_mqsr LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS "-g -O2 -march=x86-64 -std=c++20")

find_package(Eigen3 3.4 REQUIRED NO_MODULE)

set(FDAPDE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/third_party")
include_directories("${FDAPDE_ROOT}" "${FDAPDE_ROOT}/fdaPDE/core")

add_executable(mqsr_trimming src/mqsr_trimming.cpp)
target_link_libraries(mqsr_trimming Eigen3::Eigen)

add_executable(mqsr_fit src/mqsr_fit.cpp)
target_link_libraries(mqsr_fit Eigen3::Eigen)

add_executable(mqsr_cv src/mqsr_cv.cpp)
target_link_libraries(mqsr_cv Eigen3::Eigen)

add_executable(mqsr_boot src/mqsr_boot.cpp)
target_link_libraries(mqsr_boot Eigen3::Eigen)
