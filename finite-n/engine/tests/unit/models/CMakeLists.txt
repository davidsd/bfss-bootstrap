# Structure checks of the model files (POSIX sh; docs/MODEL_FORMAT.md). The check step verifies their algebra.
add_test(NAME models_structure COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/check_structure.sh ${PROJECT_SOURCE_DIR})
