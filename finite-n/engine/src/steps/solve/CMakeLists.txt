# The solve step (docs/SDP.md §1): the prepared SDP in free form, solved by SDPA-DD with its full ladder.
add_library(step_solve STATIC solve_step.cpp)
target_link_libraries(step_solve PUBLIC mqm_plan mqm_exact)
target_compile_options(step_solve PRIVATE -Wall -Wextra)
