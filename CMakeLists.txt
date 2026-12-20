# Pandia: rotate and orient circular genomes for multiple sequence alignment.
# Self-contained C++17 program; needs a C++17 compiler, CMake >= 3.13 and zlib.
#
#   cmake -S . -B build            # Release build by default
#   cmake --build build -j
#   ctest --test-dir build         # unit tests and a run on examples/apes6.fasta (CMake >= 3.20;
#                                  # otherwise: cd build && ctest)
#   cmake --install build --prefix ~/.local    # installs bin/pandia
#
# Options: -DPANDIA_STATIC=ON links the executable fully statically (Linux release binaries),
#          -DPANDIA_BUILD_TESTS=OFF skips the tests.
cmake_minimum_required(VERSION 3.13)

# The version is defined once, in cpp/src/version.hpp: MAJOR.MINOR.PATCH with an optional
# pre-release suffix (e.g. 0.2.0-dev). project() takes the numeric part only;
# PANDIA_VERSION_FULL (with the suffix) is what `pandia --version` prints.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/cpp/src/version.hpp" _pandia_version_line
     REGEX "^#define PANDIA_VERSION \"[0-9]+\\.[0-9]+\\.[0-9]+(-[0-9A-Za-z.]+)?\"")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+(-[0-9A-Za-z.]+)?" PANDIA_VERSION_FULL "${_pandia_version_line}")
string(REGEX MATCH "^[0-9]+\\.[0-9]+\\.[0-9]+" PANDIA_VERSION "${PANDIA_VERSION_FULL}")
if(NOT PANDIA_VERSION)
  message(FATAL_ERROR "could not read PANDIA_VERSION from cpp/src/version.hpp")
endif()

project(pandia VERSION ${PANDIA_VERSION} LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()
# Same optimization as the Makefile (and as the binary used in the article).
set(CMAKE_CXX_FLAGS_RELEASE "-O3" CACHE STRING "Release flags" FORCE)

option(PANDIA_STATIC "Link the executable fully statically (Linux)" OFF)
option(PANDIA_BUILD_TESTS "Build and register the tests" ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# No fused multiply-add contraction anywhere: k-mer distances and the guide tree must have the
# same last bits on every platform (FMA is used by default on arm64, e.g. Apple silicon). The
# sources also disable it with a GCC pragma, which clang ignores.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-ffp-contract=off)
endif()

if(PANDIA_STATIC AND APPLE)
  message(FATAL_ERROR "PANDIA_STATIC is for Linux; macOS does not support fully static executables")
endif()
if(PANDIA_STATIC)
  set(ZLIB_USE_STATIC_LIBS ON)  # honored by FindZLIB from CMake 3.24
  set(CMAKE_FIND_LIBRARY_SUFFIXES .a)
endif()
find_package(ZLIB REQUIRED)
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

set(PANDIA_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/cpp/src)
add_library(pandia_core STATIC
  ${PANDIA_SRC_DIR}/align.cpp
  ${PANDIA_SRC_DIR}/graph.cpp
  ${PANDIA_SRC_DIR}/kmers.cpp
  ${PANDIA_SRC_DIR}/pipeline.cpp
  ${PANDIA_SRC_DIR}/poa.cpp
  ${PANDIA_SRC_DIR}/seqio.cpp
  ${PANDIA_SRC_DIR}/tree.cpp
  ${PANDIA_SRC_DIR}/util.cpp)
target_include_directories(pandia_core PUBLIC ${PANDIA_SRC_DIR})
target_link_libraries(pandia_core PUBLIC ZLIB::ZLIB Threads::Threads)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(pandia_core PUBLIC stdc++fs)  # std::filesystem before GCC 9
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(pandia_core PRIVATE -Wall -Wextra)
endif()

add_executable(pandia ${PANDIA_SRC_DIR}/main.cpp)
target_link_libraries(pandia PRIVATE pandia_core)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(pandia PRIVATE -Wall -Wextra)
endif()
if(PANDIA_STATIC)
  target_link_options(pandia PRIVATE -static)
  # With glibc < 2.34 a static executable must contain all of libpthread, or std::thread crashes
  # (weak symbols left unresolved); harmless with newer glibc, where libpthread is empty.
  target_link_libraries(pandia PRIVATE -Wl,--whole-archive -lpthread -Wl,--no-whole-archive)
endif()

include(GNUInstallDirs)
install(TARGETS pandia RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

if(PANDIA_BUILD_TESTS)
  enable_testing()
  set(PANDIA_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests)
  foreach(t test_align test_graph test_pipeline test_rng)
    add_executable(${t} ${PANDIA_TEST_DIR}/${t}.cpp)
    target_link_libraries(${t} PRIVATE pandia_core)
    add_test(NAME ${t} COMMAND ${t} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  endforeach()
  # End-to-end run on the six great-ape mitogenomes of the quick start (README), checked
  # against the truth table: every genome placed, the three reverse-complemented ones flipped.
  add_test(NAME example_apes6
           COMMAND ${CMAKE_COMMAND}
                   -DPANDIA=$<TARGET_FILE:pandia>
                   -DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/examples/apes6.fasta
                   -DTRUTH=${CMAKE_CURRENT_SOURCE_DIR}/examples/apes6.truth.tsv
                   -DOUT=${CMAKE_CURRENT_BINARY_DIR}/example_apes6/apes6
                   -P ${PANDIA_TEST_DIR}/run_example.cmake)
  # Determinism: the same input run with -t 1 and with -t 4 must give byte-identical FASTA,
  # report and GFA (results must not depend on the number of threads).
  add_test(NAME example_apes6_threads
           COMMAND ${CMAKE_COMMAND}
                   -DPANDIA=$<TARGET_FILE:pandia>
                   -DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/examples/apes6.fasta
                   -DTRUTH=${CMAKE_CURRENT_SOURCE_DIR}/examples/apes6.truth.tsv
                   -DOUT=${CMAKE_CURRENT_BINARY_DIR}/example_apes6_threads/apes6
                   -DCHECK_THREADS=ON
                   -P ${PANDIA_TEST_DIR}/run_example.cmake)
  add_test(NAME version COMMAND pandia --version)
  string(REPLACE "." "\\." _pandia_version_re "${PANDIA_VERSION_FULL}")
  set_tests_properties(version PROPERTIES PASS_REGULAR_EXPRESSION "^pandia ${_pandia_version_re}\n?$")
endif()
