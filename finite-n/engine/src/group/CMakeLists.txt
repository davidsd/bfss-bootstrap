# Group factors and representation kinds (docs/DESIGN.md §2, §5).
add_library(mqm_group STATIC group.cpp characters.cpp symmetric.cpp)
target_link_libraries(mqm_group PUBLIC mqm_exact)
target_compile_options(mqm_group PRIVATE -Wall -Wextra)
