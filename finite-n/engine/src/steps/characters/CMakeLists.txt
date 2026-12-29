# The characters step, version one (docs/DESIGN.md §7). A step links only the library layers (§3.2).
add_library(step_characters STATIC characters_step.cpp)
target_link_libraries(step_characters PUBLIC mqm_plan mqm_group)
target_compile_options(step_characters PRIVATE -Wall -Wextra)
