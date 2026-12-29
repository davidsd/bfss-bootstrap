# The plan layer (docs/DESIGN.md §3.1, §3.4): model + state + run options -> plan tables; payload sections; certified
# sector bases (sectors: layout, points, draws, values, the keys output read back); model operators compiled to
# networks with their Weyl symbols and Moyal products (operators).
add_library(mqm_plan STATIC plan.cpp payload.cpp sectors.cpp operators.cpp monomials.cpp symmetries.cpp factored.cpp moments.cpp open_content.cpp casimirs.cpp units.cpp open_operators.cpp open_projector.cpp open_coordinates.cpp gram.cpp slot_weights.cpp unit_probes.cpp)
target_include_directories(mqm_plan PUBLIC ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(mqm_plan PUBLIC mqm_model mqm_tensor mqm_group mqm_exact)
target_compile_options(mqm_plan PRIVATE -Wall -Wextra)
