#pragma once

#include "simple_line_tdma.hpp"

namespace simple_adi {

using Field = std::vector<std::vector<double>>;

struct Box {
    int firstI, lastI, firstJ, lastJ;
};

struct AdiWorkspace {
    Field half;
    std::vector<double> line;

    AdiWorkspace(const Field& zero, int nx, int ny)
        : half(zero), line(std::max(nx, ny) + 2, 0.0) {}
};

struct Direction {
    Field lower, diagonal, upper; // A_dir = diagonal - lower - upper.
    Field inverse, ratio;        // TDMA factors of A_dir + shift*I.

    explicit Direction(const Field& zero)
        : lower(zero), diagonal(zero), upper(zero), inverse(zero), ratio(zero) {}
};

// (Ax + Ay) phi = rhs. Every coefficient crossing the box is zero;
// the caller incorporates the corresponding boundary condition in diagonal/rhs.
struct AdiSystem {
    Box box;
    Direction x, y;
    Field rhs;
    double shift = 0.0;

    AdiSystem(const Field& zero, Box box) : box(box), x(zero), y(zero), rhs(zero) {}

    double upperBound() const {
        double bound = 0.0;
        for (int j = box.firstJ; j <= box.lastJ; ++j) {
            for (int i = box.firstI; i <= box.lastI; ++i) {
                bound = std::max({bound,
                    std::abs(x.diagonal[j][i]) + x.lower[j][i] + x.upper[j][i],
                    std::abs(y.diagonal[j][i]) + y.lower[j][i] + y.upper[j][i]});
            }
        }
        return bound;
    }

    void factor(double newShift) {
        if (!(newShift > 0.0) || !std::isfinite(newShift))
            throw std::runtime_error("Nonpositive/nonfinite ADI shift");
        shift = newShift;
        for (int j = box.firstJ; j <= box.lastJ; ++j) {
            factorSimpleLine(box.firstI, box.lastI,
                [&](int i) { return x.lower[j][i]; },
                [&](int i) { return x.diagonal[j][i] + shift; },
                [&](int i) { return x.upper[j][i]; },
                [&](int i) -> double& { return x.inverse[j][i]; },
                [&](int i) -> double& { return x.ratio[j][i]; });
        }
        for (int i = box.firstI; i <= box.lastI; ++i) {
            factorSimpleLine(box.firstJ, box.lastJ,
                [&](int j) { return y.lower[j][i]; },
                [&](int j) { return y.diagonal[j][i] + shift; },
                [&](int j) { return y.upper[j][i]; },
                [&](int j) -> double& { return y.inverse[j][i]; },
                [&](int j) -> double& { return y.ratio[j][i]; });
        }
    }

    void cycle(Field& phi, AdiWorkspace& work) const {
        Field& half = work.half;
        // Peaceman–Rachford ADI: (Ax+sI) half = rhs + (sI-Ay) phi^k.
        for (int j = box.firstJ; j <= box.lastJ; ++j) {
            solveSimpleLine(box.firstI, box.lastI,
                [&](int i) { return x.lower[j][i]; },
                [&](int i) { return x.inverse[j][i]; },
                [&](int i) { return x.ratio[j][i]; },
                [&](int i) {
                    return rhs[j][i] + (shift - y.diagonal[j][i]) * phi[j][i]
                         + y.lower[j][i] * phi[j - 1][i] + y.upper[j][i] * phi[j + 1][i];
                },
                [&](int i, double value) { half[j][i] = value; }, work.line);
        }
        // (Ay+sI) phi^(k+1) = rhs + (sI-Ax) half. Read only half on the RHS.
        for (int i = box.firstI; i <= box.lastI; ++i) {
            solveSimpleLine(box.firstJ, box.lastJ,
                [&](int j) { return y.lower[j][i]; },
                [&](int j) { return y.inverse[j][i]; },
                [&](int j) { return y.ratio[j][i]; },
                [&](int j) {
                    return rhs[j][i] + (shift - x.diagonal[j][i]) * half[j][i]
                         + x.lower[j][i] * half[j][i - 1] + x.upper[j][i] * half[j][i + 1];
                },
                [&](int j, double value) { phi[j][i] = value; }, work.line);
        }
    }
};

} // namespace simple_adi
