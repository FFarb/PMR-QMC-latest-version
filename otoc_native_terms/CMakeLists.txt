cmake_minimum_required(VERSION 3.16)
project(validated_pmr_term_otoc_v1 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
add_executable(pmr_term_otoc_benchmark src/pmr_term_otoc_benchmark.cpp)
target_include_directories(pmr_term_otoc_benchmark PRIVATE src)
target_compile_definitions(pmr_term_otoc_benchmark PRIVATE
  PARTICLE_NUMBER_TARGET=-1 EVEN_SUBLATTICE_TARGET=-1 ODD_SUBLATTICE_TARGET=-1)
