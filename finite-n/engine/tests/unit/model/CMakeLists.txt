# Unit tests of the model-file parser (docs/MODEL_FORMAT.md). Every test is named model_parse_*.
set(MODEL_PARSE_TESTS example statements expressions symmetries errors relabel)
foreach(t ${MODEL_PARSE_TESTS})
  add_executable(model_parse_${t} test_${t}.cpp)
  target_link_libraries(model_parse_${t} PRIVATE mqm_model)
  target_compile_options(model_parse_${t} PRIVATE -Wall -Wextra)
  add_test(NAME model_parse_${t} COMMAND model_parse_${t})
endforeach()
target_compile_definitions(model_parse_relabel PRIVATE
  MQM_TOOLS_DIR="${PROJECT_SOURCE_DIR}/tools" MQM_SCRATCH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
