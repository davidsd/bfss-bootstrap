# The rows step (docs/ROWS.md): the state's row families over complete multiplier spaces, network Moyal products,
# rows on the certified keys, the row-space rank.
add_library(step_rows STATIC rows_step.cpp)
target_link_libraries(step_rows PUBLIC mqm_plan mqm_model mqm_tensor mqm_group mqm_exact)
target_compile_options(step_rows PRIVATE -Wall -Wextra)
