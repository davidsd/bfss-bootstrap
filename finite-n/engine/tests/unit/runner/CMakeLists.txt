# Unit tests of the runner (store, records, commands, engine digest) and of the check step's payload encoding. Each test
# is a program named runner_<name>, so the pattern '^(runner|cli)_' selects them; it is given a scratch directory in the
# build tree and, where it needs it, the source tree's src/ directory.
function(mqm_runner_test name)
  add_executable(runner_${name} test_${name}.cpp)
  target_link_libraries(runner_${name} PRIVATE mqm_runner)
  target_compile_options(runner_${name} PRIVATE -Wall -Wextra)
  add_test(NAME runner_${name}
    COMMAND runner_${name} ${CMAKE_CURRENT_BINARY_DIR}/work_${name} ${PROJECT_SOURCE_DIR}/src)
endfunction()

mqm_runner_test(identity)
mqm_runner_test(store)
mqm_runner_test(record)
mqm_runner_test(engine_digest)
mqm_runner_test(commands)
mqm_runner_test(check_payload)
