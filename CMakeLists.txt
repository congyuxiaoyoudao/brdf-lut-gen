cmake_minimum_required(VERSION 3.16)
project(brdf-lut-gen)

set(CMAKE_CXX_STANDARD 14)

include_directories(ext)

add_executable(brdf-lut-gen IntegrateBRDF.cpp)
