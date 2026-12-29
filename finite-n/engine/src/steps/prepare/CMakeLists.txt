# The prepare step (docs/SDP.md §1): the SDP in key coordinates (Gram blocks, exact rows, objective, observables).
add_library(step_prepare STATIC prepare_step.cpp)
target_link_libraries(step_prepare PUBLIC mqm_plan mqm_model mqm_tensor mqm_group mqm_exact)
target_compile_options(step_prepare PRIVATE -Wall -Wextra)
