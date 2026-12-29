# Unit tests, one directory per engine layer or step (docs/BRIEF_TEMPLATE.md §5). Each task owns its directory and its
# CMakeLists.txt, so tasks never edit the same build file. A directory is added once it exists.
foreach(layer exact group tensor algebra model expand runner check cli models characters plan characters_step keys rows elimination units)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${layer}/CMakeLists.txt)
    add_subdirectory(${layer})
  endif()
endforeach()
