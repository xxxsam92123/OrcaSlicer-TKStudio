#if defined(USE_CATCH_AMALGAMATED) || !__has_include(<catch2/catch_all.hpp>)
#include "catch_amalgamated.hpp"
#else
#include <catch2/catch_all.hpp>
#include <catch2/catch_test_macros.hpp>
#endif

#include "libslic3r/Memory.hpp"

#include <oneapi/tbb/scalable_allocator.h>

#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace Slic3r;

// What a resident set size means depends on the platform and on what the allocator did before the
// test ran, so these tests assert the API's contract - a plausible value, a peak that bounds the
// current size, and a trim that is safe to call and repeat - never a specific number of bytes.
// Reclaim amounts are not asserted: they depend on the allocator, the OS and the timing of the
// page reclaim, none of which a test can pin down.

TEST_CASE("Process RSS queries report a resident set size", "[Memory]")
{
    const size_t current = current_process_rss_bytes();
    const size_t peak    = peak_process_rss_bytes();

#if defined(_WIN32) || defined(__linux__) || defined(__APPLE__)
    CHECK(current > 0);
    CHECK(peak > 0);
    // The peak happened at some point before "now", so it can never be below the current size.
    CHECK(peak >= current);
#else
    // Platforms without a memory query report 0 rather than a made-up number.
    CHECK(current == 0);
    CHECK(peak == 0);
#endif
}

TEST_CASE("Trimming the process memory is safe after a large allocation", "[Memory]")
{
    // A chunk large enough to leave the allocator holding real pages, then freed: exactly the shape
    // of working set a finished slice leaves behind.
    constexpr size_t chunk_size = 8 * 1024 * 1024;
    std::vector<char> chunk(chunk_size);
    std::memset(chunk.data(), 0x5A, chunk_size);
    chunk.clear();
    chunk.shrink_to_fit();

    CHECK_NOTHROW(trim_allocator_caches());
    CHECK_NOTHROW(trim_process_memory());
    // Trimming twice must not fail either: the second call finds nothing to release.
    CHECK_NOTHROW(trim_allocator_caches());
    CHECK_NOTHROW(trim_process_memory());

#if defined(_WIN32) || defined(__linux__) || defined(__APPLE__)
    // The process is still measurable after trimming.
    CHECK(current_process_rss_bytes() > 0);
#endif
}

TEST_CASE("Allocator initialization can be repeated", "[Memory]")
{
    // Configured from both entry points (GUI and command line), and a test binary may call it in
    // any order; it must therefore be harmless to run more than once.
    CHECK_NOTHROW(initialize_memory_allocator());
    CHECK_NOTHROW(initialize_memory_allocator());
}

namespace {

// Fragments the heap behind allocate/release, frees most of it and checks that a trim gives the memory back.
void check_trim_reclaims_memory(void* (*allocate)(size_t), void (*release)(void*))
{
    const size_t initial_rss = current_process_rss_bytes();

    std::vector<void*> temp_ptrs;
    std::vector<void*> pinned_ptrs;

    constexpr size_t num_allocs = 50000;
    constexpr size_t chunk_size = 1024; // 1 KB chunks

    temp_ptrs.reserve(num_allocs);
    for (size_t i = 0; i < num_allocs; ++i) {
        void* p = allocate(chunk_size);
        if (p) {
            std::memset(p, 0xAA, chunk_size);
            temp_ptrs.push_back(p);
        }
        if (i % 200 == 0) {
            void* pinned = allocate(32);
            if (pinned) {
                std::memset(pinned, 0x55, 32);
                pinned_ptrs.push_back(pinned);
            }
        }
    }

    const size_t peak_rss = current_process_rss_bytes();

    // Free the temporary buffers, keeping the small pinned objects to cause heap fragmentation
    for (void* p : temp_ptrs) {
        release(p);
    }
    temp_ptrs.clear();

    const size_t pre_trim_rss = current_process_rss_bytes();

    // Perform memory trim
    CHECK(trim_process_memory());

    const size_t post_trim_rss = current_process_rss_bytes();

    // Clean up pinned objects
    for (void* p : pinned_ptrs) {
        release(p);
    }
    pinned_ptrs.clear();

    // Final trim
    trim_process_memory();

#if defined(__linux__) && defined(__GLIBC__)
    // Strict regression checks:
    // 1. Post-trim RSS must not exceed pre-trim RSS.
    CHECK(post_trim_rss <= pre_trim_rss);
#else
    // Allow up to 1MB tolerance for OS/allocator metadata overhead (e.g. Darwin zone traversal)
    CHECK(post_trim_rss <= pre_trim_rss + (1024 * 1024));
#endif
    // 2. Post-trim RSS must be significantly less than peak RSS.
    if (peak_rss > initial_rss + (10 * 1024 * 1024)) {
        CHECK(post_trim_rss < peak_rss);
    }
}

} // namespace

TEST_CASE("Memory trimming reclaims fragmented tbbmalloc memory", "[Memory]")
{
    check_trim_reclaims_memory(scalable_malloc, scalable_free);
}

// Elsewhere, as on Windows, the trim does not reach the malloc heap.
#if (defined(__linux__) && defined(__GLIBC__)) || defined(__APPLE__)
TEST_CASE("Memory trimming reclaims fragmented malloc memory", "[Memory]")
{
    check_trim_reclaims_memory(std::malloc, std::free);
}
#endif
