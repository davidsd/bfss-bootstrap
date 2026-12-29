# Unit tests of the checks of step 1 (src/model/check.cpp). Every test is named check_* so that ctest -R '^check_'
# selects it.
foreach(name oscillator supersymmetric factors symmetries audit threads models)
  add_executable(check_${name}_test ${name}_test.cpp)
  target_link_libraries(check_${name}_test PRIVATE mqm_model)
  target_compile_options(check_${name}_test PRIVATE -Wall -Wextra)
  target_compile_definitions(check_${name}_test PRIVATE
    MQM_TOOLS_DIR="${PROJECT_SOURCE_DIR}/tools" MQM_MODELS_DIR="${PROJECT_SOURCE_DIR}/models"
    MQM_SCRATCH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  add_test(NAME check_${name} COMMAND check_${name}_test)
endforeach()
