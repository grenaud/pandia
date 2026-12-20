// Small utilities shared by all modules: logging and a parallel-for.
#pragma once
#include <atomic>
#include <cstdio>
#include <functional>
#include <string>
#include <thread>
#include <vector>

namespace pandia {

// 0 = warnings only, 1 = info (default), 2 = debug. Messages go to stderr as
// "pandia: LEVEL: message", like the Python logger.
extern int g_verbosity;
void log_info(const std::string& msg);
void log_warn(const std::string& msg);
void log_debug(const std::string& msg);

// Run f(i) for i in [0, n) on up to `threads` threads (dynamic scheduling). f must be
// thread-safe; results are written by index so they do not depend on the thread count.
inline void parallel_for(size_t n, int threads, const std::function<void(size_t)>& f) {
    if (threads <= 1 || n <= 1) {
        for (size_t i = 0; i < n; ++i) f(i);
        return;
    }
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    size_t nt = std::min<size_t>(threads, n);
    for (size_t t = 0; t < nt; ++t)
        pool.emplace_back([&] {
            for (size_t i; (i = next.fetch_add(1)) < n;) f(i);
        });
    for (auto& th : pool) th.join();
}

}  // namespace pandia
