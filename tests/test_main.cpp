// Test runner. Usage: run_tests [substring ...]
// With arguments, only tests whose name contains one of them run.
#include <chrono>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>

#include "testlib.hpp"

namespace testlib {

std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

namespace {
int g_failures_in_test = 0;
}

void report_failure(const char* file, int line, const std::string& what) {
    ++g_failures_in_test;
    const char* base = std::strrchr(file, '/');
    std::printf("    %s:%d: %s\n", base ? base + 1 : file, line, what.c_str());
}

}  // namespace testlib

int main(int argc, char** argv) {
    using clock = std::chrono::steady_clock;
    auto& tests = testlib::registry();
    int passed = 0, failed = 0, skipped = 0;
    auto start = clock::now();
    for (const auto& t : tests) {
        if (argc > 1) {
            bool match = false;
            for (int i = 1; i < argc; ++i)
                if (std::strstr(t.name, argv[i])) match = true;
            if (!match) continue;
        }
        testlib::g_failures_in_test = 0;
        bool skip = false;
        std::string skip_reason;
        try {
            t.fn();
        } catch (const testlib::Skipped& s) {
            skip = true;
            skip_reason = s.reason;
        } catch (const std::exception& e) {
            testlib::report_failure(t.file, 0, std::string("uncaught exception: ") + e.what());
        } catch (...) {
            testlib::report_failure(t.file, 0, "uncaught exception");
        }
        if (skip && testlib::g_failures_in_test == 0) {
            ++skipped;
            std::printf("SKIP %s (%s)\n", t.name, skip_reason.c_str());
        } else if (testlib::g_failures_in_test == 0) {
            ++passed;
        } else {
            ++failed;
            std::printf("FAIL %s\n", t.name);
        }
    }
    double secs = std::chrono::duration<double>(clock::now() - start).count();
    std::printf("unit tests: %d passed, %d failed, %d skipped (%.2f s)\n", passed, failed, skipped,
                secs);
    return failed == 0 ? 0 : 1;
}
