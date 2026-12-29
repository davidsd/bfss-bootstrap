#pragma once
// What the build bakes in (src/runner/engine_info.cmake): the commit of the source tree. The engine digest itself is
// engine_digest() of store.h. Private to the runner.
#include <string>

namespace mqm::runner {

// 40 lowercase hexadecimal characters: the commit of the source tree at build time, or forty zeros when the tree is not
// a git checkout.
std::string build_commit();

}  // namespace mqm::runner
