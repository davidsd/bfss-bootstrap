# Unit tests of the expansion (src/model/expand.cpp). Every test is named expand_* so that ctest -R '^expand_' selects it.
foreach(name factors brackets settings threads models words)
  add_executable(expand_${name}_test ${name}_test.cpp)
  target_link_libraries(expand_${name}_test PRIVATE mqm_model)
  target_compile_options(expand_${name}_test PRIVATE -Wall -Wextra)
  target_compile_definitions(expand_${name}_test PRIVATE
    MQM_TOOLS_DIR="${PROJECT_SOURCE_DIR}/tools" MQM_MODELS_DIR="${PROJECT_SOURCE_DIR}/models"
    MQM_SCRATCH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  add_test(NAME expand_${name} COMMAND expand_${name}_test)
endforeach()
