# Unit tests of the plan and characters steps (src/steps/plan, src/steps/characters). Every test is named
# characters_step_* so that ctest -R '^characters_step_' selects it.
foreach(name sectors modes restrictions threads relabel)
  add_executable(characters_step_${name}_test ${name}_test.cpp)
  target_link_libraries(characters_step_${name}_test PRIVATE step_plan step_characters)
  target_compile_options(characters_step_${name}_test PRIVATE -Wall -Wextra)
  target_compile_definitions(characters_step_${name}_test PRIVATE MQM_MODELS_DIR="${PROJECT_SOURCE_DIR}/models")
  add_test(NAME characters_step_${name} COMMAND characters_step_${name}_test)
endforeach()
