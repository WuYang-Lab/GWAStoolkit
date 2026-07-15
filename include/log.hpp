#ifndef GWASKIT_LOG_HPP
#define GWASKIT_LOG_HPP

#include <iostream>
#include <mutex>
#include <ostream>
#include <string>

extern std::ostream* g_log;
extern bool g_log_to_console;
extern bool g_verbose;
extern std::mutex g_log_mutex;

inline void LOG_INFO(const std::string& msg) {
    std::lock_guard<std::mutex> lock(g_log_mutex);

    if (g_log_to_console) std::cout << "[INFO] " << msg << std::endl;
    if (g_log) (*g_log) << "[INFO] " << msg << '\n';
}

inline void LOG_WARN(const std::string& msg) {
    std::lock_guard<std::mutex> lock(g_log_mutex);

    if (g_log_to_console) std::cout << "[WARN] " << msg << std::endl;
    if (g_log) (*g_log) << "[WARN] " << msg << '\n';
}

inline void LOG_VERBOSE(const std::string& msg) {
    if (!g_verbose) return;
    std::lock_guard<std::mutex> lock(g_log_mutex);

    if (g_log_to_console) std::cout << "[DEBUG] " << msg << std::endl;
    if (g_log) (*g_log) << "[DEBUG] " << msg << '\n';
}

inline void LOG_ERROR(const std::string& msg) {
    std::lock_guard<std::mutex> lock(g_log_mutex);

    if (g_log_to_console) std::cerr << "[ERROR] " << msg << std::endl;
    if (g_log) (*g_log) << "[ERROR] " << msg << '\n';
}

#endif
