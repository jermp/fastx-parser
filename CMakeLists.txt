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

# gzip back end: the bundled ISA-L (external/isa-l, built automatically) by
# default; zlib (2-3x slower) only on explicit -DFASTX_PARSER_WITH_ISAL=OFF.
option(FASTX_PARSER_WITH_ISAL "Decompress gzip with the bundled ISA-L" ON)
if(FASTX_PARSER_WITH_ISAL)
    set(ISAL_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/isa-l)
    if(NOT EXISTS ${ISAL_SOURCE_DIR}/Makefile.unx)
        message(FATAL_ERROR "fastx-parser: bundled ISA-L sources not found in "
                            "${ISAL_SOURCE_DIR}. Run:\n"
                            "  git submodule update --init --recursive")
    endif()
    find_program(MAKE_EXECUTABLE NAMES gmake make)
    if(NOT MAKE_EXECUTABLE)
        message(FATAL_ERROR "fastx-parser: GNU make is required to build the bundled ISA-L.")
    endif()
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "(x86_64|AMD64|amd64|i.86)")
        find_program(NASM_EXECUTABLE nasm)
        if(NOT NASM_EXECUTABLE)
            message(FATAL_ERROR "fastx-parser: nasm is required to assemble the bundled "
                                "ISA-L on x86 (no root needed: 'conda install nasm', or a "
                                "prebuilt binary from nasm.us in ~/bin). Alternatively, "
                                "configure with -DFASTX_PARSER_WITH_ISAL=OFF to use zlib, "
                                "which is 2-3x slower on gzipped input.")
        endif()
    endif()
    # Build isa-l.a out of source (Makefile.unx builds in its working directory).
    set(ISAL_BUILD_DIR ${CMAKE_CURRENT_BINARY_DIR}/isa-l-build)
    set(ISAL_LIBRARY ${ISAL_BUILD_DIR}/bin/isa-l.a)
    file(GLOB_RECURSE ISAL_SOURCES ${ISAL_SOURCE_DIR}/igzip/* ${ISAL_SOURCE_DIR}/crc/*
                                   ${ISAL_SOURCE_DIR}/include/*)
    add_custom_command(
        OUTPUT ${ISAL_LIBRARY}
        COMMAND ${CMAKE_COMMAND} -E copy_directory ${ISAL_SOURCE_DIR} ${ISAL_BUILD_DIR}
        COMMAND ${MAKE_EXECUTABLE} -C ${ISAL_BUILD_DIR} -f Makefile.unx -j lib
        DEPENDS ${ISAL_SOURCES}
        COMMENT "Building bundled ISA-L (external/isa-l)"
        VERBATIM)
    add_custom_target(fastx_parser_isal_build DEPENDS ${ISAL_LIBRARY})
    # A tiny static shim guarantees isa-l.a is built before anything that links
    # fastx_parser (an INTERFACE target cannot carry the dependency itself).
    file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/fastx_parser_isal_shim.cpp
         "namespace fastx_parser { int isal_shim_anchor() { return 0; } }\n")
    add_library(fastx_parser_isal_shim STATIC
                ${CMAKE_CURRENT_BINARY_DIR}/fastx_parser_isal_shim.cpp)
    add_dependencies(fastx_parser_isal_shim fastx_parser_isal_build)
    target_include_directories(fastx_parser_isal_shim SYSTEM PUBLIC ${ISAL_SOURCE_DIR}/include)
    target_link_libraries(fastx_parser_isal_shim PUBLIC ${ISAL_LIBRARY})
    target_link_libraries(fastx_parser INTERFACE fastx_parser_isal_shim)
    message(STATUS "fastx-parser: gzip inflate with bundled ISA-L (${ISAL_SOURCE_DIR})")
else()
    find_package(ZLIB REQUIRED)
    message(STATUS "fastx-parser: gzip inflate with zlib (FASTX_PARSER_WITH_ISAL=OFF; "
                   "2-3x slower than ISA-L on gzipped input)")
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
