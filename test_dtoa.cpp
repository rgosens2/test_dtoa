#include <charconv>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <system_error>
#include <chrono>
#include <cmath>
#include <limits>
#include <cstdio>
#include <sstream>
#include <vector>

#include "zmij/zmij.h"
#include "xjb/xjb64.h"
#include "schubfach/schubfach.h"
//#include "simple/simple.h"
//#include "schubfach_java/DoubleToDecimal.h"



double values[] = {
    6.54e32,
    0.0, -0.0,
    0.1, 1.0 / 3.0,
    1e-6, 1e-7, 1e20, 1e21, // notation boundaries
    std::nextafter(1.0, 0.0),
    std::nextafter(1.0, 2.0), // adjacent doubles around 1
    std::numeric_limits<double>::denorm_min(), // smallest subnormal
    std::numeric_limits<double>::min(),        // smallest normal
    std::numeric_limits<double>::max(),
    -std::numeric_limits<double>::max(),
    M_PI,
    42.0, 1000.0,
    std::numeric_limits<double>::infinity(),
    -std::numeric_limits<double>::infinity(),
    std::numeric_limits<double>::quiet_NaN(),
    -std::numeric_limits<double>::quiet_NaN(),
    10000000000000002, // 17 digits
    0.10000000000000002,
    1.0000000000000002e16,
    9.007199254740993e15
};


struct perf {
    std::chrono::steady_clock::time_point start_;
    perf() : start_(std::chrono::steady_clock::now()) {}
    double elapsed() const {
        auto stop = std::chrono::steady_clock::now();
        std::chrono::duration<double> elapsed_seconds = stop - start_;
        return elapsed_seconds.count();
    }
};


// void show_to_chars(auto... format_args)
// {
//     const size_t buf_size = 10;
//     char buf[buf_size]{};
//     std::to_chars_result result = std::to_chars(buf, buf + buf_size, format_args...);
//
//     if (result.ec != std::errc())
//         std::cout << std::make_error_code(result.ec).message() << '\n';
//     else
//     {
//         std::string_view str(buf, result.ptr - buf);
//         std::cout << std::quoted(str) << '\n';
//     }
// }


void generate_benchmark_html(
    const std::vector<double>& scores,
    const std::vector<std::string>& labels = {"zmij", "xjb", "schubfach", "null"},
    const std::string& output_path = "scores.html",
    const std::string& title = "scores")
{
    std::ostringstream cmd;
    cmd << "python3 render_scores.py"
        << " -o \"" << output_path << "\""
        << " -t \"" << title << "\"";

    if (!labels.empty()) {
        cmd << " -l";
        for (const auto& label : labels) {
            cmd << " \"" << label << "\"";
        }
    }

    cmd << " --";
    for (double s : scores) {
        cmd << " " << s;
    }

    int rc = std::system(cmd.str().c_str());
    if (rc != 0) {
        // Handle non-zero exit code
    }
}


int main()
{
    //printf("to_chars:\t");
    //show_to_chars(42);
    // NOTE: Not in Clang 14.0.0:
    //show_to_chars(+3.14159F);
    //show_to_chars(-3.14159, std::chars_format::fixed);
    //show_to_chars(-3.14159, std::chars_format::scientific, 3);
    //show_to_chars(3.1415926535, std::chars_format::fixed, 10);

    // Output:
    // rg@MacBook-Air-M2 test_dtoa % ./test_dtoa
    // Starting performance test with 1000000000 runs...    
    // zmij:		      6.21 ns
    // xjb:		          7.40 ns
    // schubfach:	     16.10 ns
    // simple:         2000.00 ns
    // schubfach_java:	 80.57 ns
    // null:		      0.29 ns

    // NOTE: Bij 1'000'000'000 (10^9) runs zie je ook makkelijk het aantal sec
    // dat de de hele test duurt: 6.21 ns * 1000000000 = 6.21 sec.
    // Bij simple duurt de test ~2000 sec = 33 min. Ondoenlijk dus bij 10^9 runs.
    // Dit geeft duidelijk aan dat een snel dtoa algo belangrijk is.

    // NOTE: we need high num_runs otherwise timings will not be correct and
    // we might get different timings in Debugger and Terminal.
    // Also need to compile with -O3 to get the ~6 ns as reported in:
    // https://github.com/fmtlib/dtoa-benchmark
    // Here zmij is consistently faster. With dtoa-benchmark we 
    // found that xjb was slightly faster.
    // NOTE: We are now using the latest zmij from:
    // https://github.com/vitaut/zmij/commit/426f24c0a46bd67f31ab02a1799f76670ef09730
    // instead of the one from dtoa-benchmark. It is even faster.

    // Check
    printf("Checking correctness for %zu values...\n", std::size(values));
    for (double v : values) {
        char buf1[zmij::double_buffer_size]{};
        char* end1 = zmij::write(buf1, sizeof buf1, v);
        std::string_view str1(buf1, end1 - buf1);

        char buf2[33]{};  // require buf size >= 33 byte
        char* end2 = xjb64(v, buf2);
        std::string_view str2(buf2, end2 - buf2);

        // NOTE NOTE NOTE: Huge Debugger scoping probs:
        // Because we have another buf3 later in the outer scope, this buf3
        // is not found by the debugger. It only finds the outer scoped one.
        // Renaming to buf3qqq solves it. 
        // See: 
        // https://github.com/microsoft/vscode-cpptools/issues/6732
        // https://stackoverflow.com/questions/65543628/vs-code-debugger-lldb-does-not-show-correct-value
        // This is a HUGE bug.

        // NOTE: Using Vadim Chugunov's CodeLLDB debug adapter fixes the problem:
        // To use CodeLLDB (vadimcn.vscode-lldb), set "type": "lldb" in 
        // .vscode/launch.json, point "program" to your compiled executable,
        // and build your code with -g and -O0 so debug info stays accurate.
        // Unlike ms-vscode.cpptools (cppdbg), CodeLLDB talks directly to
        // liblldb and bundles its own LLDB runtime rather than routing through
        // cpptools's MI adapter.
        // NOTE: CodeLLDB outputs to Terminal by default, not to Debug Console.
        // This can be changed with: "terminal": "console" in launch.json

        char buf3qqq[44]{};  // // buf size >= 25 bytes
        char* end3 = schubfach::dtoa(v, buf3qqq);
        std::string_view str3(buf3qqq, end3 - buf3qqq);

        // char buf4[64]{};
        // char* end4 = simple_dtoa(v, buf4);
        // std::string_view str4(buf4, end4 - buf4);

        // Call statically, no need to instantiate
        //std::string str5 = schubfach_java::DoubleToDecimal::toString(v);

        // if (str1 != str2) {
        //     std::cout << "Mismatch for value: " << v << '\n';
        //     std::cout << "zmij: " << std::quoted(str1) << '\n';
        //     std::cout << "xjb:  " << std::quoted(str2) << '\n';
        // }

        // NOTE: A double has about 15–17 decimal digits of precision.
        // The C standard’s DBL_DECIMAL_DIG gives the number of significant
        // decimal digits needed to print a double so that reading it back
        // recovers the exact original value. For typical IEEE-754 doubles,
        // that value is 17.
        // NOTE: Why 0 vs 0.0 Differs
        // zmij (0 and -0): Follows the C++17 std::to_chars shortest-representation
        // convention (as well as ECMAScript/JSON JSON.stringify rules), which
        // omits a trailing .0 when there are no fractional digits needed to
        // distinguish the value. (printf %.17g does the same).
        // xjb (0.0 and -0.0): Follows the Python / Rust / yyjson convention, which
        // explicitly appends .0 to integral floating-point values so a reader or
        // downstream parser immediately knows the token represents a floating-point
        // number rather than an integer.
        static int i = 1;
        //printf("v%d:\t%.17g\nzmij:\t%.*s\nxjb:\t%.*s\n\n", i++, v, static_cast<int>(end1 - buf1), buf1, static_cast<int>(end2 - buf2), buf2);
        printf("v%d:\t\t%.17g\n", i, v);
        printf("zmij:\t\t%.*s\n", static_cast<int>(end1 - buf1), buf1);
        printf("xjb:\t\t%.*s\n", static_cast<int>(end2 - buf2), buf2);
        printf("schubfach:\t%.*s\n", static_cast<int>(end3 - buf3qqq), buf3qqq);
        //printf("simple:\t\t%.*s\n", static_cast<int>(end4 - buf4), buf4);
        //printf("schubfach_java:\t%s\n", str5.c_str());
        printf("\n");
        i++;
    }
    ///////////////

    uint num_runs = 1'000'000;//'000;

    printf("Starting performance test with %d runs...\n", num_runs);

///* 
    // zmij ///////////////////////////////////////////////
    printf("zmij:\t\t");
    char buf[zmij::double_buffer_size]{};

    char* end = nullptr;

    perf p1;
    for (uint i = 0; i < num_runs; ++i) {
        //end = zmij::write(buf, sizeof buf, 3.14159e00);
        end = zmij::write(buf, sizeof buf, values[i % std::size(values)]);
    }
    //char* end = zmij::write(buf, sizeof buf, 3.14159e00);
    double elapsed1 = p1.elapsed()/num_runs;

    //std::string_view str(buf, end - buf);
    //std::cout << std::quoted(str) << '\t';
    //printf("%.*s\n", static_cast<int>(end - buf), buf);
    printf("%10.2f ns\n", elapsed1*1e9);
    ///////////////////////////////////////////////////////


    // xjb ////////////////////////////////////////////////
    printf("xjb:\t\t");
    char buf2[33]{}; // require buf size >= 33 byte

    char* end2 = nullptr;

    perf p2;
    for (uint i = 0; i < num_runs; ++i) {
        //end2 = xjb64(3.14159e00, buf2);
        end2 = xjb64(values[i % std::size(values)], buf2);
    }
    double elapsed2 = p2.elapsed()/num_runs;

    //std::string_view str2(buf2, end2 - buf2);
    //std::cout << std::quoted(str2) << '\t';
    //printf("%.*s\n", static_cast<int>(end2 - buf2), buf2);
    printf("%10.2f ns\n", elapsed2*1e9);
    ///////////////////////////////////////////////////////
 

    // schubfach //////////////////////////////////////////
    printf("schubfach:\t");
    char buf3[25]{}; // buf size >= 25 bytes

    char* end3 = nullptr;

    perf p3;
    for (uint i = 0; i < num_runs; ++i) {
        //end3 = dtoa(3.14159e00, buf3);
        end3 = schubfach::dtoa(values[i % std::size(values)], buf3);
    }
    double elapsed3 = p3.elapsed()/num_runs;

    //std::string_view str3(buf3, end3 - buf3);
    //std::cout << std::quoted(str3) << '\t';
    //printf("%.*s\n", static_cast<int>(end3 - buf3), buf3);
    printf("%10.2f ns\n", elapsed3*1e9);
    ///////////////////////////////////////////////////////


    // simple //////////////////////////////////////////
    // printf("simple:\t\t");
    // char buf4[25]{}; // buf size >= 25 bytes

    // char* end4 = nullptr;

    // perf p4;
    // for (uint i = 0; i < num_runs; ++i) {
    //     //end4 = dtoa(3.14159e00, buf4);
    //     end4 = simple_dtoa(values[i % std::size(values)], buf4);
    // }
    // double elapsed4 = p4.elapsed()/num_runs;

    // //std::string_view str4(buf4, end4 - buf4);
    // //std::cout << std::quoted(str4) << '\t';
    // //printf("%.*s\n", static_cast<int>(end4 - buf4), buf4);
    // printf("%10.2f ns\n", elapsed4*1e9);
    ///////////////////////////////////////////////////////


    // schubfach_java /////////////////////////////////////
    // printf("schubfach_java:\t");

    // perf p5;
    // for (uint i = 0; i < num_runs; ++i) {
    //     schubfach_java::DoubleToDecimal::toString(values[i % std::size(values)]);
    // }
    // double elapsed5 = p5.elapsed()/num_runs;

    // printf("%10.2f ns\n", elapsed5*1e9);
    ///////////////////////////////////////////////////////
//*/

    // null
    printf("null:\t\t");

    perf p0;
    for (uint i = 0; i < num_runs; ++i) {
        // NOP
        __asm__ volatile("nop");
    }
    double elapsed0 = p0.elapsed()/num_runs;

    printf("%10.2f ns\n", elapsed0*1e9);
    ///////////////////////////////////////////////////////

    
    // CodeLLDB HTML visualizer
    // Build with -O0, set breakpoint on dummy, then in Debug Console:
    // script debugvis.render_scores("scores", "count")
//     int count = 4;
//     double scores[4] = {elapsed1*1e9, elapsed2*1e9, elapsed3*1e9, elapsed0*1e9};
//
//     // NOTE: Prevent the compiler from optimizing variables away at -O3
// __asm__ volatile(""
//                  : "+m"(scores[0]), "+m"(scores[1]), "+m"(scores[2]), "+m"(scores[3]), "+r"(count)
//                  :
//                  : "memory");
//
//     int dummy = 0;
    ///////////////////////////////////////////////////////
    

    // Print benchmark values as html via python
    std::vector<double> scores = {elapsed1*1e9, elapsed2*1e9, elapsed3*1e9, elapsed0*1e9};
    generate_benchmark_html(scores);
}