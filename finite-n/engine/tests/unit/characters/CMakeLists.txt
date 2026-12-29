# Unit tests of the characters library (src/group/characters.*). Every test is named characters_* so that
# ctest -R '^characters_' selects it.
foreach(name weights sectors restrictions)
  add_executable(characters_${name}_test ${name}_test.cpp)
  target_link_libraries(characters_${name}_test PRIVATE mqm_tensor mqm_group mqm_exact)
  target_compile_options(characters_${name}_test PRIVATE -Wall -Wextra)
  add_test(NAME characters_${name} COMMAND characters_${name}_test)
endforeach()

# The speed program (not a test): characters_speed N L times the invariants of every content of the three letters of
# a vector-and-spinor group times SU(N) with weight at most 2L.
add_executable(characters_speed speed.cpp)
target_link_libraries(characters_speed PRIVATE mqm_group mqm_exact)
target_compile_options(characters_speed PRIVATE -Wall -Wextra)
