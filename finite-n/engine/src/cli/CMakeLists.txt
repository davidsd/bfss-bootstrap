# The program mqm (docs/FILE_FORMATS.md §6): the command line only. args.cpp turns the arguments into the runner's
# options and cli.cpp runs the command; the executable target is added with its source, src/cli/main.cpp.
add_library(mqm_cli STATIC args.cpp cli.cpp)
target_link_libraries(mqm_cli PUBLIC mqm_runner)
target_compile_options(mqm_cli PRIVATE -Wall -Wextra)
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp)
  add_executable(mqm main.cpp)
  target_link_libraries(mqm PRIVATE mqm_cli mqm_runner)
  target_compile_options(mqm PRIVATE -Wall -Wextra)
  set_target_properties(mqm PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR})
endif()
