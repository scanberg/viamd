#pragma once

#include <core/md_common.h>

#include <stddef.h>

#include <future>
#include <vector>

// Of [0, count), in parts of at least so many, each on a thread of its own: f(first, last)
template <typename F>
void in_parts(size_t count, size_t least, const F& f) {
    constexpr size_t THREADS = 8;
    const size_t parts = MD_CLAMP(count / least, (size_t)1, THREADS);
    std::vector<std::future<void>> others;
    for (size_t i = 1; i < parts; ++i) others.push_back(std::async(std::launch::async, [&f, i, parts, count] { f(count * i / parts, count * (i + 1) / parts); }));
    f(0, count / parts);
    for (auto& o : others) o.get();
}
