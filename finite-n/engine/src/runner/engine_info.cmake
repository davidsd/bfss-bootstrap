# Run at build time by the target mqm_engine_info (src/runner/CMakeLists.txt): cmake -P engine_info.cmake with
#   SRC_DIR  the source tree's src/ directory
#   OUT      the compiler response file to write
#   GIT      the git program, or empty
#
# The engine digest is the SHA-256 of a manifest: one line "<path relative to src/><TAB><SHA-256 of the file>" for every
# file of src/ (hidden files and directories excluded), sorted by path, each line ending in LF. The response file
# defines MQM_ENGINE_DIGEST_BYTES (the 32 digest bytes) and MQM_COMMIT_BYTES (the 20 bytes of the tree's git commit,
# or zeros), as comma-separated hexadecimal bytes. It is rewritten only when its content changes, so an unchanged
# engine does not recompile anything.
file(GLOB_RECURSE found LIST_DIRECTORIES false RELATIVE "${SRC_DIR}" "${SRC_DIR}/*")
set(files "")
foreach(f IN LISTS found)
  if(f MATCHES "(^|/)\\.")
    continue()
  endif()
  list(APPEND files "${f}")
endforeach()
list(SORT files COMPARE STRING)
set(manifest "")
foreach(f IN LISTS files)
  file(SHA256 "${SRC_DIR}/${f}" content_hash)
  string(APPEND manifest "${f}\t${content_hash}\n")
endforeach()
set(manifest_file "${OUT}.manifest")
file(WRITE "${manifest_file}" "${manifest}")
file(SHA256 "${manifest_file}" engine_hex)
file(REMOVE "${manifest_file}")

set(commit_hex "0000000000000000000000000000000000000000")
if(GIT)
  get_filename_component(src_real "${SRC_DIR}/.." REALPATH)
  execute_process(COMMAND "${GIT}" -C "${src_real}" rev-parse --show-toplevel
    OUTPUT_VARIABLE top RESULT_VARIABLE top_status OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(top_status EQUAL 0)
    get_filename_component(top_real "${top}" REALPATH)
    if(top_real STREQUAL src_real)
      execute_process(COMMAND "${GIT}" -C "${src_real}" rev-parse HEAD
        OUTPUT_VARIABLE head RESULT_VARIABLE head_status OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
      if(head_status EQUAL 0 AND head MATCHES "^[0-9a-f]+$" AND NOT head STREQUAL "")
        string(LENGTH "${head}" head_length)
        if(head_length EQUAL 40)
          set(commit_hex "${head}")
        endif()
      endif()
    endif()
  endif()
endif()

function(as_bytes hex result)
  string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," bytes "${hex}")
  string(REGEX REPLACE ",$" "" bytes "${bytes}")
  set(${result} "${bytes}" PARENT_SCOPE)
endfunction()
as_bytes("${engine_hex}" engine_bytes)
as_bytes("${commit_hex}" commit_bytes)

set(content "-DMQM_ENGINE_DIGEST_BYTES=${engine_bytes}\n-DMQM_COMMIT_BYTES=${commit_bytes}\n")
file(WRITE "${OUT}.new" "${content}")
file(COPY_FILE "${OUT}.new" "${OUT}" ONLY_IF_DIFFERENT)
file(REMOVE "${OUT}.new")
