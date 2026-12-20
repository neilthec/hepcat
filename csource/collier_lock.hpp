#pragma once

#include <mutex>

namespace hepcat::integrals {

// COLLIER shares its event state, IR shifts and scales across all
// callers. Both bridges initialize that state identically. Keep one
// lock through a complete calculation, including the restoration of
// any changed settings, even when both libraries are linked.
inline std::unique_lock<std::mutex> lock_collier(void (*initialize)()) {
    static std::mutex library;
    std::unique_lock<std::mutex> lock(library);
    static std::once_flag ready;
    std::call_once(ready,initialize);
    return lock;
}

} // namespace hepcat::integrals
