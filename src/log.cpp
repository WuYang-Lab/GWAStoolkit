#include "log.hpp"

std::ostream* g_log = nullptr;
bool g_log_to_console = true;
bool g_verbose = false;
std::mutex g_log_mutex;
