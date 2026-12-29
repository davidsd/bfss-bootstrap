# Representation bases, the Clifford core and the primitive tensors (docs/DESIGN.md §4); modular-p tensor networks
# (modp*: the field, plain and Grassmann-graded contraction, primitive nodes, invariant families; docs/KEYS.md).
add_library(mqm_tensor STATIC
  sparse_qi.cpp
  clifford.cpp
  basis.cpp
  primitives.cpp
  modp.cpp
  modp_network.cpp
  modp_graded.cpp
  modp_primitives.cpp
  modp_families.cpp)
target_link_libraries(mqm_tensor PUBLIC mqm_group mqm_exact)
target_compile_options(mqm_tensor PRIVATE -Wall -Wextra)
