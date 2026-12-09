#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

// All off-diagonal coefficients below are positive: D*x = L*xW+U*xE+b.
template<class Lower, class Diagonal, class Upper, class Inverse, class Ratio>
void factorSimpleLine(int first, int last, Lower lower, Diagonal diagonal,
                      Upper upper, Inverse inverse, Ratio ratio) {
    double previous = 0.0;
    for (int k=first; k<=last; ++k) {
        const double pivot=diagonal(k)-lower(k)*previous;
        if (!(pivot>0.0) || !std::isfinite(pivot))
            throw std::runtime_error("Nonpositive/nonfinite TDMA pivot");
        inverse(k)=1.0/pivot;
        ratio(k)=(k<last ? upper(k)*inverse(k) : 0.0);
        previous=ratio(k);
    }
}

template<class Lower, class Inverse, class Ratio, class Rhs, class Assign>
void solveSimpleLine(int first, int last, Lower lower, Inverse inverse,
                     Ratio ratio, Rhs rhs, Assign assign, std::vector<double>& work) {
    work[first-1]=0.0;
    for (int k=first; k<=last; ++k)
        work[k]=(rhs(k)+lower(k)*work[k-1])*inverse(k);
    work[last+1]=0.0;
    for (int k=last; k>=first; --k) work[k]+=ratio(k)*work[k+1];
    for (int k=first; k<=last; ++k) assign(k,work[k]);
}

struct SimpleRunTimer {
    using Clock=std::chrono::steady_clock;
    Clock::time_point start=Clock::now();
    static double cpuSeconds() {
#ifdef _WIN32
        FILETIME created,exited,kernel,user;
        if(!GetProcessTimes(GetCurrentProcess(),&created,&exited,&kernel,&user)) return 0.0;
        ULARGE_INTEGER k{},u{};
        k.LowPart=kernel.dwLowDateTime;k.HighPart=kernel.dwHighDateTime;
        u.LowPart=user.dwLowDateTime;u.HighPart=user.dwHighDateTime;
        return double(k.QuadPart+u.QuadPart)*1e-7;
#else
        return double(std::clock())/CLOCKS_PER_SEC;
#endif
    }
    double cpuStart=cpuSeconds();
    const char* path=nullptr;
    long long iterations=0, momentumLines=0, pressureLines=0, pressureCycles=0;
    double momentum=0.0, continuity=0.0;
    bool converged=false;
    const char* reason="incomplete";
    ~SimpleRunTimer() {
        const double wall=std::chrono::duration<double>(Clock::now()-start).count();
        const double cpu=cpuSeconds()-cpuStart;
        if (path) {
            std::ofstream out(path);
            out << std::setprecision(17)
                << "{\"wall_seconds\":" << wall << ",\"cpu_seconds\":" << cpu
                << ",\"iterations\":" << iterations << ",\"momentum_lines\":" << momentumLines
                << ",\"pressure_lines\":" << pressureLines << ",\"pressure_cycles\":" << pressureCycles
                << ",\"converged\":" << (converged?"true":"false")
                << ",\"reason\":\"" << reason << "\",\"momentum\":";
            if (std::isfinite(momentum)) out << momentum; else out << "null";
            out << ",\"continuity\":";
            if (std::isfinite(continuity)) out << continuity; else out << "null";
            out << "}\n";
        }
        std::cout << std::setprecision(17) << "RUN_TIMING wall_seconds=" << wall
                  << " cpu_seconds=" << cpu << " iterations=" << iterations << std::endl;
    }
};
