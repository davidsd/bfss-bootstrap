# Unit tests of the command line: the argument parser, the entry point, and the built program. Each test is named
# cli_<name>, so the pattern '^(runner|cli)_' selects them.
function(mqm_cli_test name)
  add_executable(cli_${name} test_${name}.cpp)
  target_link_libraries(cli_${name} PRIVATE mqm_cli mqm_runner)
  target_include_directories(cli_${name} PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit/runner)
  target_compile_options(cli_${name} PRIVATE -Wall -Wextra)
endfunction()

mqm_cli_test(args)
add_test(NAME cli_args COMMAND cli_args ${CMAKE_CURRENT_BINARY_DIR}/work_args)
mqm_cli_test(run)
add_test(NAME cli_run COMMAND cli_run ${CMAKE_CURRENT_BINARY_DIR}/work_run)
mqm_cli_test(executable)
add_dependencies(cli_executable mqm)
add_test(NAME cli_executable COMMAND cli_executable ${CMAKE_CURRENT_BINARY_DIR}/work_executable $<TARGET_FILE:mqm>)
