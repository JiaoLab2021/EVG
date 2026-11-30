#pragma once

#include <cstddef>
#include <cstdint>
#include <exception>
#include <future>
#include <string>
#include <type_traits>
#include <utility>

#include "ThreadPool.hpp"
#include "logger.hpp"

// ------ Process-wide compute pool sized from -t ------
inline ThreadPool& shared_pool(uint32_t threads) {
    static ThreadPool* pool = new ThreadPool(threads);
    return *pool;
}

template <class F>
auto start_task(uint32_t threads, F&& task) -> std::future<std::invoke_result_t<F>> {
    if (threads > 1) return shared_pool(threads).submit(std::forward<F>(task));
    std::packaged_task<std::invoke_result_t<F>()> inline_task(std::forward<F>(task));
    auto future = inline_task.get_future();
    inline_task();
    return future;
}

template <class T>
struct Outcome {
    T value{};
    std::exception_ptr error;
    std::string diagnostics;

    T& get() {
        diagnostic_stream() << diagnostics;
        if (error) std::rethrow_exception(error);
        return value;
    }
};
