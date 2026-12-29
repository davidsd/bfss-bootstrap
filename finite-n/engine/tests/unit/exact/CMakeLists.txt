# Unit tests of the exact layer (src/exact). Every test is named exact_* so that ctest -R '^exact_' selects it.
foreach(name rational qi param_poly dense sparse sparse_large sha256)
  add_executable(exact_${name}_test ${name}_test.cpp)
  target_link_libraries(exact_${name}_test PRIVATE mqm_exact)
  target_compile_options(exact_${name}_test PRIVATE -Wall -Wextra)
  add_test(NAME exact_${name} COMMAND exact_${name}_test)
endforeach()
