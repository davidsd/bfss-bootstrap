# The keys step (docs/KEYS.md): certifies each sector's basis of invariant functionals by rank modulo a prime.
add_library(step_keys STATIC keys_step.cpp)
target_link_libraries(step_keys PUBLIC mqm_plan mqm_tensor mqm_group mqm_exact)
target_compile_options(step_keys PRIVATE -Wall -Wextra)
