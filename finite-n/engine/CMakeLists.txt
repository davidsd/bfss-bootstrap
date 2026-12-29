cmake_minimum_required(VERSION 3.28)
project(mqm_bootstrap LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Exact arithmetic (FLINT 3, which includes arb), its GMP/MPFR base, and cairo for figures.
# Release builds are tuned for the machine they run on (docs/DESIGN.md §3.5); the gate checks these flags.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64")  # 2026-12-01: an ARM Linux machine
  set(CMAKE_C_FLAGS_RELEASE "-O3 -mcpu=native -DNDEBUG")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -mcpu=native -DNDEBUG")
else()
  set(CMAKE_C_FLAGS_RELEASE "-O3 -march=skylake -DNDEBUG")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=skylake -DNDEBUG")
endif()

find_package(PkgConfig REQUIRED)
pkg_check_modules(FLINT REQUIRED IMPORTED_TARGET flint)
pkg_check_modules(GMP REQUIRED IMPORTED_TARGET gmp)
pkg_check_modules(MPFR REQUIRED IMPORTED_TARGET mpfr)
pkg_check_modules(CAIRO IMPORTED_TARGET cairo)  # optional: only the toolchain smoke test uses it

# MOSEK 11.2.0 C API, optional: only the toolchain smoke test uses it. Its header is not redistributable, so header and
# runtime libraries both come from a local install (-DMOSEK_INCLUDE_DIR=..., -DMOSEK_LIB_DIR=...); without them the
# smoke test skips its MOSEK check.
set(MOSEK_INCLUDE_DIR "" CACHE PATH "MOSEK 11.2.0 C API header directory (holding mosek.h)")
set(MOSEK_LIB_DIR "$ENV{HOME}/.local/opt/mosek-11.2.0/lib" CACHE PATH "MOSEK 11.2.0 runtime libraries")
find_path(MOSEK_HEADER_DIR mosek.h PATHS ${MOSEK_INCLUDE_DIR} NO_DEFAULT_PATH)
find_library(MOSEK_LIBRARY NAMES libmosek64.11.2.dylib mosek64.11.2 PATHS ${MOSEK_LIB_DIR} NO_DEFAULT_PATH)

enable_testing()

if(CAIRO_FOUND)
add_executable(smoke_toolchain tests/smoke_toolchain.cpp)
target_link_libraries(smoke_toolchain PRIVATE PkgConfig::FLINT PkgConfig::GMP PkgConfig::MPFR PkgConfig::CAIRO)
if(MOSEK_HEADER_DIR AND MOSEK_LIBRARY)
  target_include_directories(smoke_toolchain PRIVATE ${MOSEK_HEADER_DIR})
  target_link_libraries(smoke_toolchain PRIVATE ${MOSEK_LIBRARY})
  target_compile_definitions(smoke_toolchain PRIVATE MQM_HAVE_MOSEK=1)
  set_target_properties(smoke_toolchain PROPERTIES BUILD_RPATH ${MOSEK_LIB_DIR})
else()
  message(STATUS "MOSEK 11.2.0 not found (MOSEK_INCLUDE_DIR, MOSEK_LIB_DIR): the smoke test skips its MOSEK check")
endif()
add_test(NAME smoke_toolchain COMMAND smoke_toolchain ${CMAKE_CURRENT_BINARY_DIR}/smoke.svg)
endif()

add_test(NAME model_independence COMMAND ${PROJECT_SOURCE_DIR}/tools/check_model_independence.sh ${PROJECT_SOURCE_DIR})
add_test(NAME step_independence COMMAND ${PROJECT_SOURCE_DIR}/tools/check_step_independence.sh ${PROJECT_SOURCE_DIR})
add_test(NAME kernel_lint COMMAND ${PROJECT_SOURCE_DIR}/tools/check_kernel_lint.sh ${PROJECT_SOURCE_DIR})
add_test(NAME no_reference_reads COMMAND ${PROJECT_SOURCE_DIR}/tools/check_no_reference_reads.sh ${PROJECT_SOURCE_DIR})
add_test(NAME design_checks_selftest COMMAND ${PROJECT_SOURCE_DIR}/tests/design/selftest.sh ${PROJECT_SOURCE_DIR})
add_test(NAME source_layout COMMAND ${PROJECT_SOURCE_DIR}/tools/check_source_layout.sh ${PROJECT_SOURCE_DIR})
add_test(NAME gate_selftest COMMAND ${PROJECT_SOURCE_DIR}/tests/design/gate_selftest.sh ${PROJECT_SOURCE_DIR})

# The engine (docs/DESIGN.md §3) and the check that its interfaces compile on their own.
add_subdirectory(src)
add_executable(interfaces_compile tests/interfaces/headers_compile.cpp)
target_link_libraries(interfaces_compile PRIVATE mqm_runner mqm_model)
add_test(NAME interfaces_compile COMMAND interfaces_compile)
add_subdirectory(tests/unit)

# The independent certificate checker (docs/FILE_FORMATS.md §10): FLINT only, no engine code. The gate builds the
# program from a copy of the tree without tools/ (docs/FILE_FORMATS.md §7.1), so this target exists only where its
# source does.
if(EXISTS ${PROJECT_SOURCE_DIR}/tools/certcheck/certcheck.cpp)
  add_executable(certcheck tools/certcheck/certcheck.cpp)
  target_link_libraries(certcheck PRIVATE PkgConfig::FLINT PkgConfig::GMP)
  add_test(NAME certcheck_selftest COMMAND ${PROJECT_SOURCE_DIR}/tests/design/certcheck_selftest.sh $<TARGET_FILE:certcheck>)
endif()

# The trusted measuring tool (tools/measure; docs/DESIGN.md §11.7, G3): its wall time must be exact below its 20 ms
# sampling period. Like certcheck, it exists only where tools/ does.
if(EXISTS ${PROJECT_SOURCE_DIR}/tools/measure/measure.c)
  add_test(NAME measure_selftest COMMAND ${PROJECT_SOURCE_DIR}/tests/design/measure_selftest.sh ${PROJECT_SOURCE_DIR})
endif()
