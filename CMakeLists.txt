cmake_minimum_required(VERSION 3.14)
project(FASTX_PARSER CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)

add_library(fastx_parser INTERFACE)
add_library(fastx_parser::fastx_parser ALIAS fastx_parser)
target_include_directories(fastx_parser INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(fastx_parser INTERFACE Threads::Threads)

# gzip back end: ISA-L (fast; libisal-dev on Debian/Ubuntu, isa-l on conda-forge
# and Homebrew; or point ISAL_ROOT at a prefix), with zlib as the fallback.
option(FASTX_PARSER_WITH_ISAL "Decompress gzip with ISA-L when available" ON)
set(FASTX_PARSER_HAVE_ISAL FALSE)
if(FASTX_PARSER_WITH_ISAL)
    find_path(ISAL_INCLUDE_DIR igzip_lib.h
              HINTS ${ISAL_ROOT} PATH_SUFFIXES include include/isa-l isa-l)
    find_library(ISAL_LIBRARY NAMES isal libisal.a HINTS ${ISAL_ROOT} PATH_SUFFIXES lib lib64)
    if(ISAL_INCLUDE_DIR AND ISAL_LIBRARY)
        set(FASTX_PARSER_HAVE_ISAL TRUE)
        message(STATUS "fastx-parser: gzip inflate with ISA-L (${ISAL_LIBRARY})")
        target_include_directories(fastx_parser SYSTEM INTERFACE ${ISAL_INCLUDE_DIR})
        target_link_libraries(fastx_parser INTERFACE ${ISAL_LIBRARY})
    endif()
endif()
if(NOT FASTX_PARSER_HAVE_ISAL)
    find_package(ZLIB REQUIRED)
    message(STATUS "fastx-parser: gzip inflate with zlib (install ISA-L for best performance)")
    target_compile_definitions(fastx_parser INTERFACE FASTX_PARSER_USE_ZLIB)
    target_link_libraries(fastx_parser INTERFACE ZLIB::ZLIB)
endif()

if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    add_executable(bench test/bench.cpp)
    target_link_libraries(bench PRIVATE fastx_parser)
    target_compile_options(bench PRIVATE -O3 -Wall -Wextra)

    enable_testing()
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
        add_test(NAME fastx_parser_tests
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test/run_tests.py
                         $<TARGET_FILE:bench>)
    endif()
endif()
