# Unit tests of the tensor layer (src/tensor). Every test is named tensor_* so that ctest -R '^tensor_' selects it.
foreach(name clifford basis primitives)
  add_executable(tensor_${name}_test ${name}_test.cpp)
  target_link_libraries(tensor_${name}_test PRIVATE mqm_tensor mqm_group mqm_exact)
  target_compile_options(tensor_${name}_test PRIVATE -Wall -Wextra)
  add_test(NAME tensor_${name} COMMAND tensor_${name}_test)
endforeach()
# Modular-p networks (src/tensor/modp*).
foreach(name modp_network modp_primitives modp_families)
  add_executable(tensor_${name}_test ${name}_test.cpp)
  target_link_libraries(tensor_${name}_test PRIVATE mqm_tensor mqm_group mqm_exact)
  target_compile_options(tensor_${name}_test PRIVATE -Wall -Wextra)
  add_test(NAME tensor_${name} COMMAND tensor_${name}_test)
endforeach()
