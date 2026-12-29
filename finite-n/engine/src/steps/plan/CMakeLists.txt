# The plan step, version one (docs/DESIGN.md §3.4, §7). A step links only the library layers (§3.2).
add_library(step_plan STATIC plan_step.cpp)
target_link_libraries(step_plan PUBLIC mqm_plan)
target_compile_options(step_plan PRIVATE -Wall -Wextra)
