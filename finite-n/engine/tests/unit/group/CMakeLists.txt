# Unit tests of the group layer (src/group). Every test is named group_* so that ctest -R '^group_' selects it.
add_executable(group_dimensions_test dimensions_test.cpp)
target_link_libraries(group_dimensions_test PRIVATE mqm_group)
target_compile_options(group_dimensions_test PRIVATE -Wall -Wextra)
add_test(NAME group_dimensions COMMAND group_dimensions_test)
