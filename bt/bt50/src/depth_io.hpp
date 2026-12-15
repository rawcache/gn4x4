#pragma once
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>

namespace depth_io {
constexpr std::size_t chunk = 16u << 20;

[[noreturn]] inline void fail(const char* op, const std::string& file, std::size_t offset) {
    const int err = errno;
    throw std::runtime_error(std::string(op) + " " + file + " at byte " + std::to_string(offset)
                             + (err ? std::string(": ") + std::strerror(err) : " (stream error)"));
}

inline void save(const std::string& path, const void* data, std::size_t n) {
    const auto tmp = path + ".tmp";
    errno = 0;
    std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
    if (!f) fail("open", tmp, 0);
    for (std::size_t i = 0; i < n; i += chunk) {
        errno = 0;
        f.write(static_cast<const char*>(data) + i, std::min(chunk, n - i));
        if (!f) fail("write", tmp, i);
    }
    errno = 0;
    f.close();
    if (!f) fail("close", tmp, n);
    if (std::rename(tmp.c_str(), path.c_str()) != 0) fail("rename to", path, n);
}

inline void load(const std::string& path, void* data, std::size_t n) {
    errno = 0;
    std::ifstream f(path, std::ios::binary);
    if (!f) fail("open", path, 0);
    for (std::size_t i = 0; i < n; i += chunk) {
        errno = 0;
        f.read(static_cast<char*>(data) + i, std::min(chunk, n - i));
        if (!f) fail("read", path, i);
    }
    if (f.peek() != EOF || f.bad()) throw std::runtime_error("unexpected table length or read error: " + path);
}
}
