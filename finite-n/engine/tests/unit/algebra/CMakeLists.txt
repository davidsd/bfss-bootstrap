# Unit tests of the algebra layer (src/algebra). Every test is named algebra_* so that ctest -R '^algebra_' selects it.
foreach(name components symbol conventions properties)
  add_executable(algebra_${name}_test ${name}_test.cpp)
  target_link_libraries(algebra_${name}_test PRIVATE mqm_algebra)
  target_compile_options(algebra_${name}_test PRIVATE -Wall -Wextra)
  add_test(NAME algebra_${name} COMMAND algebra_${name}_test)
endforeach()
