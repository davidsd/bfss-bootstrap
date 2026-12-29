# Letter components, brackets and graded Weyl symbols (docs/DESIGN.md §3.1).
find_package(Threads REQUIRED)
add_library(mqm_algebra STATIC components.cpp weyl.cpp)
target_link_libraries(mqm_algebra PUBLIC mqm_exact Threads::Threads)
target_compile_options(mqm_algebra PRIVATE -Wall -Wextra)
