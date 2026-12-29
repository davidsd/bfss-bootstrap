# The check step, version one (docs/DESIGN.md §7). A step links only the library layers (§3.2).
# payload.cpp needs nothing of the model layer but its plain data types, so the payload encoding links on its own;
# check_step.cpp needs the model layer's implementation, and links once that layer has sources.
add_library(step_check STATIC check_step.cpp payload.cpp)
target_link_libraries(step_check PUBLIC mqm_model mqm_plan)
target_compile_options(step_check PRIVATE -Wall -Wextra)
