# Exact arithmetic over FLINT and GMP, and SHA-256 through CommonCrypto (docs/DESIGN.md §3.7, §10.1).
find_package(Threads REQUIRED)
add_library(mqm_exact STATIC
  rational.cpp
  qi.cpp
  param_poly.cpp
  dense.cpp
  sparse.cpp
  multimodular.cpp
  parallel.cpp
  sha256.cpp)
target_include_directories(mqm_exact PUBLIC ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(mqm_exact PUBLIC PkgConfig::FLINT PkgConfig::GMP PRIVATE Threads::Threads)
target_compile_options(mqm_exact PRIVATE -Wall -Wextra)
if(NOT APPLE)  # SHA-256 through OpenSSL's libcrypto where CommonCrypto is absent
  find_package(OpenSSL REQUIRED)
  target_link_libraries(mqm_exact PRIVATE OpenSSL::Crypto)
endif()
