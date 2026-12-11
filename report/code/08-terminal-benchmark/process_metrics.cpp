#include <Rcpp.h>
#include <chrono>
#include <sys/resource.h>

// [[Rcpp::export]]
double clock_seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// [[Rcpp::export]]
double peak_rss_mib() {
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0)
        Rcpp::stop("getrusage failed");
#ifdef __APPLE__
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
#elif defined(__linux__)
    return static_cast<double>(usage.ru_maxrss) / 1024.0;
#else
    Rcpp::stop("Peak RSS units are only specified here for macOS and Linux");
#endif
}
