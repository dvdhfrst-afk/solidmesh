// A very small unit test harness: TEST registers a function, CHECK macros
// record failures without stopping the run, SKIP_TEST marks a test skipped.
#ifndef SOLIDMESH_TESTLIB_HPP
#define SOLIDMESH_TESTLIB_HPP

#include <cmath>
#include <cstdio>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

namespace testlib {

struct TestCase {
    const char* name;
    const char* file;
    std::function<void()> fn;
};

std::vector<TestCase>& registry();

struct Registrar {
    Registrar(const char* name, const char* file, std::function<void()> fn) {
        registry().push_back({name, file, std::move(fn)});
    }
};

// Thrown by SKIP_TEST to leave a test early.
struct Skipped {
    std::string reason;
};

void report_failure(const char* file, int line, const std::string& what);

template <class T>
std::string show(const T& v) {
    std::ostringstream os;
    os.precision(17);
    os << v;
    return os.str();
}

}  // namespace testlib

#define SM_TEST_CONCAT2(a, b) a##b
#define SM_TEST_CONCAT(a, b) SM_TEST_CONCAT2(a, b)

#define TEST(name)                                                                     \
    static void name();                                                                \
    static ::testlib::Registrar SM_TEST_CONCAT(name, _registrar)(#name, __FILE__, name); \
    static void name()

#define CHECK(cond)                                                                \
    do {                                                                           \
        if (!(cond)) ::testlib::report_failure(__FILE__, __LINE__, "CHECK(" #cond ")"); \
    } while (0)

#define CHECK_EQ(a, b)                                                                     \
    do {                                                                                   \
        auto sm_va = (a);                                                                  \
        auto sm_vb = (b);                                                                  \
        if (!(sm_va == sm_vb))                                                             \
            ::testlib::report_failure(__FILE__, __LINE__,                                  \
                                      "CHECK_EQ(" #a ", " #b "): " + ::testlib::show(sm_va) + \
                                          " != " + ::testlib::show(sm_vb));                \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                  \
    do {                                                                                       \
        double sm_va = static_cast<double>(a);                                                 \
        double sm_vb = static_cast<double>(b);                                                 \
        double sm_tol = static_cast<double>(tol);                                              \
        if (!(std::fabs(sm_va - sm_vb) <= sm_tol))                                             \
            ::testlib::report_failure(__FILE__, __LINE__,                                      \
                                      "CHECK_NEAR(" #a ", " #b "): " + ::testlib::show(sm_va) + \
                                          " vs " + ::testlib::show(sm_vb) + " (tolerance " +    \
                                          ::testlib::show(sm_tol) + ")");                      \
    } while (0)

// Relative tolerance check: |a - b| <= rel * max(|a|, |b|, 1e-300).
#define CHECK_REL(a, b, rel)                                                                  \
    do {                                                                                      \
        double sm_va = static_cast<double>(a);                                                \
        double sm_vb = static_cast<double>(b);                                                \
        double sm_scale = std::fmax(std::fmax(std::fabs(sm_va), std::fabs(sm_vb)), 1e-300);   \
        if (!(std::fabs(sm_va - sm_vb) <= (rel) * sm_scale))                                  \
            ::testlib::report_failure(__FILE__, __LINE__,                                     \
                                      "CHECK_REL(" #a ", " #b "): " + ::testlib::show(sm_va) + \
                                          " vs " + ::testlib::show(sm_vb));                   \
    } while (0)

#define CHECK_THROWS(expr)                                                                \
    do {                                                                                  \
        bool sm_threw = false;                                                            \
        try {                                                                             \
            (void)(expr);                                                                 \
        } catch (...) {                                                                   \
            sm_threw = true;                                                              \
        }                                                                                 \
        if (!sm_threw)                                                                    \
            ::testlib::report_failure(__FILE__, __LINE__, "CHECK_THROWS(" #expr ") did not throw"); \
    } while (0)

// Checks that expr throws solidmesh::Error with the given code.
#define CHECK_THROWS_CODE(expr, error_code)                                                    \
    do {                                                                                       \
        bool sm_ok = false;                                                                    \
        std::string sm_what = "did not throw";                                                 \
        try {                                                                                  \
            (void)(expr);                                                                      \
        } catch (const ::solidmesh::Error& sm_e) {                                             \
            sm_ok = sm_e.code() == (error_code);                                               \
            sm_what = std::string("threw '") + sm_e.what() + "' with another code";            \
        } catch (const std::exception& sm_e) {                                                 \
            sm_what = std::string("threw a non-solidmesh exception: ") + sm_e.what();          \
        }                                                                                      \
        if (!sm_ok)                                                                            \
            ::testlib::report_failure(__FILE__, __LINE__,                                      \
                                      "CHECK_THROWS_CODE(" #expr ", " #error_code "): " + sm_what); \
    } while (0)

#define SKIP_TEST(reason) throw ::testlib::Skipped{reason}

#endif
