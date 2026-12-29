# The elimination step (docs/ROWS.md "Elimination"): exact reduced echelon form of the rows by multimodular RREF.
add_library(step_elimination STATIC elimination_step.cpp)
target_link_libraries(step_elimination PUBLIC mqm_plan mqm_tensor mqm_exact)
target_compile_options(step_elimination PRIVATE -Wall -Wextra)
