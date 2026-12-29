# The Gram step (docs/GRAM.md §4, docs/SDP.md §1): the units of every block and their exact Gram entries.
add_library(step_gram STATIC gram_step.cpp)
target_link_libraries(step_gram PUBLIC mqm_plan mqm_model mqm_tensor mqm_group mqm_exact)
target_compile_options(step_gram PRIVATE -Wall -Wextra)
