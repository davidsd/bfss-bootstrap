# The model-file parser, expansion and the checks of step 1 (docs/DESIGN.md §5; docs/MODEL_FORMAT.md).
add_library(mqm_model STATIC parse.cpp expand.cpp check.cpp)
target_include_directories(mqm_model PUBLIC ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(mqm_model PUBLIC mqm_algebra mqm_tensor mqm_group mqm_exact)
target_compile_options(mqm_model PRIVATE -Wall -Wextra)
