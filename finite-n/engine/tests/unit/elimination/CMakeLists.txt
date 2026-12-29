# The elimination step on small hand-made systems: rational and Gaussian solved maps, the inconsistency flag, and the
# exact check refusing corrupted maps.
add_executable(elimination_step_test step_test.cpp)
target_link_libraries(elimination_step_test PRIVATE step_elimination)
target_compile_options(elimination_step_test PRIVATE -Wall -Wextra)
add_test(NAME elimination_step COMMAND elimination_step_test)
