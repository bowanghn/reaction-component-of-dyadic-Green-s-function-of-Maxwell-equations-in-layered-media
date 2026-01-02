project(SommerfeldIntegral_TEST)

cmake_minimum_required(VERSION 3.5)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_C_COMPILER "gcc")
set(CMAKE_CXX_COMPILER "g++")

set(CMAKE_CXX_FLAGS "${CMAKE_C_FLAGS} -Wall -O3")

file(GLOB src_codes ${PROJECT_SOURCE_DIR}/*.cpp)

add_executable(test ${src_codes})
