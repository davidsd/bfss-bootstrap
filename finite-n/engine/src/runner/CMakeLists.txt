# The store, records and the program commands; it registers every step version (docs/DESIGN.md §3.3).

# The engine digest and the commit are computed at build time, on every build, by engine_info.cmake and handed to
# engine_info.cpp through a compiler response file (no generated source file). The file is rewritten only when its
# content changes.
find_program(MQM_GIT git)
set(MQM_ENGINE_RSP ${CMAKE_CURRENT_BINARY_DIR}/engine_info.rsp)
add_custom_target(mqm_engine_info
  BYPRODUCTS ${MQM_ENGINE_RSP}
  COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${PROJECT_SOURCE_DIR}/src -DOUT=${MQM_ENGINE_RSP} -DGIT=${MQM_GIT}
          -P ${CMAKE_CURRENT_SOURCE_DIR}/engine_info.cmake
  COMMENT "Computing the engine digest"
  VERBATIM)

# The commands' glue for the check step (mqm gate --step 1 and mqm run of the check step).
add_library(mqm_runner_gate_check OBJECT gate_check.cpp)
target_link_libraries(mqm_runner_gate_check PRIVATE step_check mqm_exact)
target_compile_definitions(mqm_runner_gate_check PRIVATE MQM_MODELS_DIR="${PROJECT_SOURCE_DIR}/models")
target_compile_options(mqm_runner_gate_check PRIVATE -Wall -Wextra)

# The commands' glue for the plan and characters steps (mqm gate --step 2 and mqm run of those steps).
add_library(mqm_runner_gate_step2 OBJECT gate_step2.cpp)
target_link_libraries(mqm_runner_gate_step2 PRIVATE step_check step_plan step_characters mqm_exact)
target_compile_definitions(mqm_runner_gate_step2 PRIVATE MQM_MODELS_DIR="${PROJECT_SOURCE_DIR}/models")
target_compile_options(mqm_runner_gate_step2 PRIVATE -Wall -Wextra)

add_library(mqm_runner STATIC store.cpp record.cpp commands.cpp engine_info.cpp $<TARGET_OBJECTS:mqm_runner_gate_check>
            $<TARGET_OBJECTS:mqm_runner_gate_step2>)
set_source_files_properties(engine_info.cpp PROPERTIES
  COMPILE_OPTIONS "@${MQM_ENGINE_RSP}"
  OBJECT_DEPENDS "${MQM_ENGINE_RSP}")
add_dependencies(mqm_runner mqm_engine_info)
target_link_libraries(mqm_runner PUBLIC step_check step_plan step_characters mqm_exact)
target_compile_options(mqm_runner PRIVATE -Wall -Wextra)
