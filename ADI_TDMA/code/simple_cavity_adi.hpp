#pragma once

#include "adi_tdma.hpp"
#include "cavity_mesh.hpp"
#include "simple_anderson_acceleration.hpp"
#include <array>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>

#ifndef SOLVER_ALPHA_U
#define SOLVER_ALPHA_U 0.5
#endif
#ifndef SOLVER_ALPHA_P
#define SOLVER_ALPHA_P 0.1
#endif
#ifndef SOLVER_MOMENTUM_SWEEPS
#define SOLVER_MOMENTUM_SWEEPS 3
#endif
#ifndef SOLVER_PRESSURE_SWEEPS
#define SOLVER_PRESSURE_SWEEPS 200
#endif
#ifndef SOLVER_MAX_ITERATIONS
#define SOLVER_MAX_ITERATIONS 1000000
#endif
#ifndef SOLVER_TOLERANCE
#define SOLVER_TOLERANCE 1e-8
#endif
#ifndef SOLVER_DEFER_CONTINUATION
// Preserve existing builds that explicitly request a fixed weight.
#ifdef SOLVER_DEFER_GAMMA
#define SOLVER_DEFER_CONTINUATION 0
#else
#define SOLVER_DEFER_CONTINUATION 0
#endif
#endif
#ifndef SOLVER_DEFER_GAMMA
#define SOLVER_DEFER_GAMMA 1.0
#endif
#ifndef SOLVER_DEFER_STAGE_TOLERANCE
#define SOLVER_DEFER_STAGE_TOLERANCE 1e-4
#endif
#ifndef SOLVER_PROBE_INTERVAL
#define SOLVER_PROBE_INTERVAL 0
#endif
// Anderson acceleration of the outer SIMPLE map (0 = off). Every INTERVAL
// iterations a proposal is made; it is accepted only if it lowers the original
// momentum residual and does not inflate the continuity residual.
#ifndef SOLVER_ANDERSON_DEPTH
#define SOLVER_ANDERSON_DEPTH 0
#endif
#ifndef SOLVER_ANDERSON_INTERVAL
#define SOLVER_ANDERSON_INTERVAL 20
#endif
#ifndef SOLVER_LOG_INTERVAL
#define SOLVER_LOG_INTERVAL 100
#endif

namespace simple_adi {

enum class Scheme { quick, minmod, vanleer, cds };
enum class Component { u, v };

struct MomentumCell {
    double east, west, north, south, diagonal, source;
};
using MomentumField = std::vector<std::vector<MomentumCell>>;

struct Residual {
    int iteration;
    double momentum, continuity;
};

inline void updateMaxResidual(double& maximum, double residual) {
    maximum = std::isfinite(residual) ? std::max(maximum, std::abs(residual))
                                     : std::numeric_limits<double>::infinity();
}

inline void applyVelocityBC(Field& u, Field& v, int nx, int ny, double lid) {
    for (int j = 1; j <= ny; ++j) {
        u[j][1] = u[j][nx + 1] = 0.0;
        v[j][0] = -v[j][1];
        v[j][nx + 1] = -v[j][nx];
    }
    for (int i = 1; i <= nx; ++i) {
        v[1][i] = v[ny + 1][i] = 0.0;
        u[0][i] = -u[1][i];
        u[ny + 1][i] = 2.0 * lid - u[ny][i];
    }
}

// Same deferred corrections and upwind fallback as the iterative versions,
// generalized to a nonuniform mesh. F is positive outward, (dj, di) points to
// the neighboring control volume. `node` holds the node coordinates and `face`
// the face coordinates (face[k] lies between node k and k+1) along the axis of
// the face being evaluated. With flow-aligned differences
//   up = phi_C - phi_UU, down = phi_D - phi_C
// and spacings d1 = |x_C - x_UU|, d2 = |x_D - x_C|, df = |x_f - x_C|:
//   QUICK   : quadratic through UU, C, D evaluated at the face
//   Minmod / van Leer: phi_f - phi_C = df * limited slope of up/d1 and down/d2
// CDS uses the two adjacent nodes and needs no second upstream node.
template<Scheme scheme>
double deferredFace(const Field& phi, int j, int i, int dj, int di, double F, int lastJ, int lastI,
                    const std::vector<double>& node, const std::vector<double>& face) {
    if (F == 0.0) return 0.0;
    const int sign = F > 0.0 ? 1 : -1;
    const int uj = F > 0.0 ? j : j + dj;
    const int ui = F > 0.0 ? i : i + di;
    if constexpr (scheme == Scheme::cds) {
        const int k0 = dj != 0 ? j : i;
        const int k1 = dj != 0 ? j + dj : i + di;
        const int ku = F > 0.0 ? k0 : k1;
        const double fraction = std::abs(face[std::min(k0, k1)] - node[ku])
                              / std::abs(node[k1] - node[k0]);
        const double down = F > 0.0 ? phi[j + dj][i + di] - phi[j][i]
                                    : phi[j][i] - phi[j + dj][i + di];
        return -F * fraction * down;
    }
    const int jj = uj - sign * dj, ii = ui - sign * di;
    if (jj < 1 || jj > lastJ || ii < 1 || ii > lastI) return 0.0;

    const double upwind = phi[uj][ui];
    const double up = upwind - phi[jj][ii];
    const double down = phi[uj + sign * dj][ui + sign * di] - upwind;

    const int step = dj != 0 ? dj : di;                  // axis direction of this face
    const int pU = dj != 0 ? uj : ui;                    // upwind node index along the axis
    const int pLow = dj != 0 ? std::min(j, j + dj) : std::min(i, i + di);
    const double d1 = std::abs(node[pU] - node[pU - sign * step]);
    const double d2 = std::abs(node[pU + sign * step] - node[pU]);
    const double df = std::abs(face[pLow] - node[pU]);

    if constexpr (scheme == Scheme::quick) {
        const double wDown = df / d2 + df * (df - d2) / (d2 * (d1 + d2));
        const double wUp = -df * (df - d2) / (d1 * (d1 + d2));
        return -F * (wDown * down + wUp * up);
    } else if constexpr (scheme == Scheme::minmod) {
        if ((up <= 0.0 && down >= 0.0) || (up >= 0.0 && down <= 0.0)) return 0.0;
        const double sl = up / d1, sr = down / d2;
        return -F * df * std::copysign(std::min(std::abs(sl), std::abs(sr)), sl);
    } else if constexpr (scheme == Scheme::vanleer) {
        if (!((up > 0.0 && down > 0.0) || (up < 0.0 && down < 0.0))) return 0.0;
        const double sl = up / d1, sr = down / d2;
        return -F * df * (2.0 * sl * sr / (sl + sr)); // harmonic-mean slope
    }
    return 0.0; // CDS returned before the upstream-stencil check.
}

template<Scheme scheme, Component component>
void assembleMomentum(MomentumField& coefficients, const Field& u, const Field& v,
                      Box box, const Mesh& mesh, double gamma) {
    // rho = mu = 1; Q is the field transported by the face fluxes below.
    // Face fluxes are mass fluxes through the control-volume faces. Faces that span
    // two pressure cells use the half-sum of the cell face fluxes, so the flux
    // balance equals the discrete continuity residual exactly on any mesh.
    const Field& Q = component == Component::u ? u : v;
    const auto& nodeX = component == Component::u ? mesh.uxN : mesh.vxN;
    const auto& faceX = component == Component::u ? mesh.uxF : mesh.vxF;
    const auto& nodeY = component == Component::u ? mesh.uyN : mesh.vyN;
    const auto& faceY = component == Component::u ? mesh.uyF : mesh.vyF;
    const auto& dxp = mesh.dxp;
    const auto& dyp = mesh.dyp;
    const int lastJ = box.lastJ + (component == Component::v ? 1 : 0);
    const int lastI = box.lastI + (component == Component::u ? 1 : 0);
    for (int j = box.firstJ; j <= box.lastJ; ++j) {
        for (int i = box.firstI; i <= box.lastI; ++i) {
            double Fe, Fw, Fn, Fs, De, Dw, Dn, Ds;
            if constexpr (component == Component::u) {
                // CV: width xc[i]-xc[i-1] = spanX[i-1], height dyp[j].
                Fe = 0.5 * (u[j][i] + u[j][i + 1]) * dyp[j];
                Fw = 0.5 * (u[j][i - 1] + u[j][i]) * dyp[j];
                Fn = 0.5 * (v[j + 1][i - 1] * dxp[i - 1] + v[j + 1][i] * dxp[i]);
                Fs = 0.5 * (v[j][i - 1] * dxp[i - 1] + v[j][i] * dxp[i]);
                De = dyp[j] / dxp[i];
                Dw = dyp[j] / dxp[i - 1];
                Dn = mesh.spanX[i - 1] / mesh.spanY[j];
                Ds = mesh.spanX[i - 1] / mesh.spanY[j - 1];
            } else {
                // CV: width dxp[i], height yc[j]-yc[j-1] = spanY[j-1].
                Fe = 0.5 * (u[j - 1][i + 1] * dyp[j - 1] + u[j][i + 1] * dyp[j]);
                Fw = 0.5 * (u[j - 1][i] * dyp[j - 1] + u[j][i] * dyp[j]);
                Fn = 0.5 * (v[j][i] + v[j + 1][i]) * dxp[i];
                Fs = 0.5 * (v[j - 1][i] + v[j][i]) * dxp[i];
                De = mesh.spanY[j - 1] / mesh.spanX[i];
                Dw = mesh.spanY[j - 1] / mesh.spanX[i - 1];
                Dn = dxp[i] / dyp[j];
                Ds = dxp[i] / dyp[j - 1];
            }

            auto& a = coefficients[j][i];
            a.east = De + std::max(-Fe, 0.0);
            a.west = Dw + std::max( Fw, 0.0);
            a.north = Dn + std::max(-Fn, 0.0);
            a.south = Ds + std::max( Fs, 0.0);
            a.diagonal = a.east + a.west + a.north + a.south + (Fe - Fw + Fn - Fs);
            if (gamma == 0.0) {
                a.source = 0.0; // Pure first-order upwind control.
            } else {
                a.source = gamma * (deferredFace<scheme>(Q, j, i, 0, 1, Fe, lastJ, lastI, nodeX, faceX)
                         + deferredFace<scheme>(Q, j, i, 0, -1, -Fw, lastJ, lastI, nodeX, faceX)
                         + deferredFace<scheme>(Q, j, i, 1, 0, Fn, lastJ, lastI, nodeY, faceY)
                         + deferredFace<scheme>(Q, j, i, -1, 0, -Fs, lastJ, lastI, nodeY, faceY));
            }
        }
    }
}

template<Component component>
double momentumSource(const MomentumCell& a, const Field& p,
                      int j, int i, double faceArea) {
    const double pOther = component == Component::u ? p[j][i - 1] : p[j - 1][i];
    return -(p[j][i] - pOther) * faceArea + a.source;
}

template<Component component>
void buildPredictor(AdiSystem& eq, const MomentumField& coefficients, const Field& old,
                    const Field& p, Field& d, const Mesh& mesh, double alphaU, double lid) {
    const Box box = eq.box;
    for (int j = box.firstJ; j <= box.lastJ; ++j) {
        for (int i = box.firstI; i <= box.lastI; ++i) {
            const auto& a = coefficients[j][i];
            // Pressure acts on the face normal to the velocity component.
            const double faceArea = component == Component::u ? mesh.dyp[j] : mesh.dxp[i];
            const double relaxed = a.diagonal / alphaU;
            if (!(relaxed > 0.0) || !std::isfinite(relaxed))
                throw std::runtime_error("Nonpositive/nonfinite momentum diagonal");
            // Preserve the original relaxation reference and SIMPLE correction
            // coefficient: under-relax the original equation before eliminating ghosts.
            d[j][i] = faceArea / relaxed;
            eq.rhs[j][i] = momentumSource<component>(a, p, j, i, faceArea)
                         + (1.0 - alphaU) * relaxed * old[j][i];

            // Split the excess diagonal equally between x and y. Their sum is
            // the full relaxed diagonal, plus any terms from reflected ghosts.
            const double xSum = a.west + a.east, ySum = a.south + a.north;
            const double extra = 0.5 * (relaxed - (xSum + ySum));
            eq.x.diagonal[j][i] = xSum + extra;
            eq.y.diagonal[j][i] = ySum + extra;
            eq.x.lower[j][i] = i > box.firstI ? a.west : 0.0;
            eq.x.upper[j][i] = i < box.lastI ? a.east : 0.0;
            eq.y.lower[j][i] = j > box.firstJ ? a.south : 0.0;
            eq.y.upper[j][i] = j < box.lastJ ? a.north : 0.0;

            // Normal wall velocities are zero; tangential ghosts reflect the
            // adjacent face (q_ghost = 2*q_wall - q_interior).
            if constexpr (component == Component::u) {
                if (j == box.firstJ) eq.y.diagonal[j][i] += a.south;
                if (j == box.lastJ) {
                    eq.y.diagonal[j][i] += a.north;
                    eq.rhs[j][i] += 2.0 * lid * a.north;
                }
            } else {
                if (i == box.firstI) eq.x.diagonal[j][i] += a.west;
                if (i == box.lastI) eq.x.diagonal[j][i] += a.east;
            }
        }
    }
    eq.factor(0.5 * eq.upperBound());
}

inline double netFlux(const Field& u, const Field& v, int j, int i, const Mesh& mesh) {
    return (u[j][i + 1] - u[j][i]) * mesh.dyp[j] + (v[j + 1][i] - v[j][i]) * mesh.dxp[i];
}

inline void factorPressure(AdiSystem& eq, const Field& dU, const Field& dV, const Mesh& mesh) {
    const int nx = mesh.nx, ny = mesh.ny;
    double minX = std::numeric_limits<double>::infinity(), minY = minX;
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            // dU and dV are zero at impermeable walls. Internal face
            // coefficients are shared by the adjacent pressure cells.
            const double dy = mesh.dyp[j], dx = mesh.dxp[i];
            const double w = dU[j][i] * dy, e = dU[j][i + 1] * dy;
            const double s = dV[j][i] * dx, n = dV[j + 1][i] * dx;
            eq.x.lower[j][i] = w;
            eq.x.upper[j][i] = e;
            eq.x.diagonal[j][i] = w + e;
            eq.y.lower[j][i] = s;
            eq.y.upper[j][i] = n;
            eq.y.diagonal[j][i] = s + n;
            if (i < nx) minX = std::min(minX, e);
            if (j < ny) minY = std::min(minY, n);
        }
    }
    // Fixed shift for this pressure solve: geometric mean of directional
    // spectral bounds (the lower estimate excludes each line's constant mode).
    constexpr double pi = 3.14159265358979323846;
    const double sx = std::sin(0.5 * pi / nx), sy = std::sin(0.5 * pi / ny);
    const double lower = 4.0 * std::min(minX * sx * sx, minY * sy * sy);
    eq.factor(std::sqrt(lower) * std::sqrt(eq.upperBound()));
}

inline double pressureResidual(const AdiSystem& eq, const Field& p, int j, int i) {
    const double center = p[j][i];
    return eq.x.lower[j][i] * (center - p[j][i - 1])
         + eq.x.upper[j][i] * (center - p[j][i + 1])
         + eq.y.lower[j][i] * (center - p[j - 1][i])
         + eq.y.upper[j][i] * (center - p[j + 1][i]) - eq.rhs[j][i];
}

template<Component component>
void checkMomentum(double& maximum, Box box, const MomentumField& coefficients,
                   const Field& q, const Field& p, const Mesh& mesh) {
    for (int j = box.firstJ; j <= box.lastJ; ++j) {
        for (int i = box.firstI; i <= box.lastI; ++i) {
            const auto& a = coefficients[j][i];
            const double faceArea = component == Component::u ? mesh.dyp[j] : mesh.dxp[i];
            updateMaxResidual(maximum, a.east * q[j][i + 1] + a.west * q[j][i - 1]
                + a.north * q[j + 1][i] + a.south * q[j - 1][i]
                + momentumSource<component>(a, p, j, i, faceArea) - a.diagonal * q[j][i]);
        }
    }
}

inline bool writeTecplot(const char* schemeName, const Mesh& grid, double lid,
                         const Field& u, const Field& v, const std::vector<Residual>& history) {
    const int nx = grid.nx, ny = grid.ny;
    const std::string mesh = std::to_string(nx) + "x" + std::to_string(ny);
    std::ostringstream name;
    name << schemeName << "_adi_tdma_" << mesh;
    // Stretched meshes get their own file name so uniform results are never overwritten.
    if (!grid.uniform()) name << "_rx=" << grid.rx << "_ry=" << grid.ry;
    name << "_Re=" << std::abs(lid) << ".plt";
    const std::filesystem::path outputDir = "results";
    std::error_code ec;
    std::filesystem::create_directories(outputDir, ec);
    if (ec) {
        std::cerr << "Cannot create results directory: " << ec.message() << '\n';
        return false;
    }
    const std::string filename = (outputDir / name.str()).generic_string();
    std::ofstream out(filename);
    if (!out) {
        std::cerr << "Cannot open " << filename << " for writing.\n";
        return false;
    }
    out << "VARIABLES = \"x\", \"y\", \"velocity\", \"U\", \"V\", "
           "\"Iteration\", \"Momentum Residual\", \"Continuity Residual\"\n"
        << "ZONE T=\"" << mesh << " mesh\", I=" << nx << ", J=" << ny << ", F=POINT\n";
    for (int j = 1; j <= ny; ++j) {
        for (int i = 1; i <= nx; ++i) {
            const double uc = 0.5 * (u[j][i] + u[j][i + 1]);
            const double vc = 0.5 * (v[j][i] + v[j + 1][i]);
            out << std::fixed << std::setprecision(8) << grid.xc[i] << '\t' << grid.yc[j]
                << std::scientific << std::setprecision(12) << '\t' << std::hypot(uc, vc)
                << '\t' << uc << '\t' << vc << "\t0\t0\t0\n";
        }
    }
    out << "ZONE T=\"Residual History\", I=" << history.size() << ", F=POINT\n";
    for (const Residual& r : history)
        out << "0\t0\t0\t0\t0\t" << r.iteration << '\t' << r.momentum << '\t' << r.continuity << '\n';
    out.close();
    if (!out) {
        std::cerr << "Failed to write " << filename << ".\n";
        return false;
    }
    std::cout << "Re = " << std::abs(lid) << "\nWrote " << filename << '\n';
    return true;
}

template<Scheme scheme>
int run() {
    constexpr double alphaU = SOLVER_ALPHA_U, alphaP = SOLVER_ALPHA_P;
    constexpr int momentumSweeps = SOLVER_MOMENTUM_SWEEPS;
    constexpr int probeInterval = SOLVER_PROBE_INTERVAL;
    constexpr int maxPressureSweeps = SOLVER_PRESSURE_SWEEPS, maxIterations = SOLVER_MAX_ITERATIONS;
    constexpr double tolerance = SOLVER_TOLERANCE, pressureRelativeTolerance = 0.005;
    constexpr bool continuationRequested = SOLVER_DEFER_CONTINUATION == 1;
    constexpr int aaDepth = SOLVER_ANDERSON_DEPTH, aaInterval = SOLVER_ANDERSON_INTERVAL;
    constexpr int logInterval = SOLVER_LOG_INTERVAL;
    static_assert(aaDepth >= 0 && aaInterval > 0 && logInterval > 0);
    constexpr double fixedGamma = SOLVER_DEFER_GAMMA, stageTolerance = SOLVER_DEFER_STAGE_TOLERANCE;
    constexpr std::array<double, 5> gammaStages{0.0, 0.25, 0.5, 0.75, 1.0};
    static_assert(alphaU > 0.0 && alphaU <= 1.0 && alphaP > 0.0 && alphaP <= 1.0);
    static_assert(momentumSweeps > 0 && maxPressureSweeps > 0 && maxIterations > 0 && tolerance > 0.0);
    static_assert(probeInterval >= 0);
    static_assert(SOLVER_DEFER_CONTINUATION == 0 || SOLVER_DEFER_CONTINUATION == 1);
    static_assert(fixedGamma >= 0.0 && fixedGamma <= 1.0);
    static_assert(stageTolerance > 0.0 && stageTolerance <= std::numeric_limits<double>::max());

    // Input: "nx ny rx ry U" (rx, ry = cell-to-cell stretching ratio from the walls
    // toward the middle; 1 = uniform). The legacy "nx ny U" form means a uniform mesh.
    int nx = 0, ny = 0;
    double rx = 1.0, ry = 1.0, lid = 0.0;
    const int maxGridSize = std::numeric_limits<int>::max() - 2;
    std::cout << "Enter nx ny rx ry U (or legacy: nx ny U): ";
    std::string line;
    std::vector<std::string> tokens;
    while (tokens.empty() && std::getline(std::cin, line)) {
        std::istringstream words(line);
        for (std::string word; words >> word;) tokens.push_back(word);
    }
    const auto parseNumber = [](const std::string& text, double& value) {
        char* end = nullptr;
        value = std::strtod(text.c_str(), &end);
        return end != text.c_str() && *end == '\0' && std::isfinite(value);
    };
    double nxValue = 0.0, nyValue = 0.0;
    bool inputOk = tokens.size() == 3 || tokens.size() == 5;
    if (inputOk) {
        inputOk = parseNumber(tokens[0], nxValue) && parseNumber(tokens[1], nyValue)
               && parseNumber(tokens.back(), lid);
        if (inputOk && tokens.size() == 5) inputOk = parseNumber(tokens[2], rx) && parseNumber(tokens[3], ry);
    }
    if (inputOk) {
        inputOk = nxValue >= 2 && nyValue >= 2 && nxValue <= maxGridSize && nyValue <= maxGridSize
               && nxValue == std::floor(nxValue) && nyValue == std::floor(nyValue) && rx > 0.0 && ry > 0.0;
        nx = static_cast<int>(nxValue);
        ny = static_cast<int>(nyValue);
    }
    if (!inputOk) {
        std::cerr << "Enter integers nx, ny >= 2, stretching ratios rx, ry > 0 and a finite lid velocity U\n"
                     "(\"nx ny rx ry U\", or \"nx ny U\" for a uniform mesh).\n";
        return 1;
    }
    std::unique_ptr<Mesh> meshPtr;
    try {
        meshPtr = std::make_unique<Mesh>(nx, ny, rx, ry);
    } catch (const std::runtime_error& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    const Mesh& mesh = *meshPtr;
    {
        const auto extent = [](const std::vector<double>& width, int n) {
            double lo = width[1], hi = width[1];
            for (int k = 1; k <= n; ++k) { lo = std::min(lo, width[k]); hi = std::max(hi, width[k]); }
            return std::pair<double, double>{lo, hi};
        };
        const auto xr = extent(mesh.dxp, nx), yr = extent(mesh.dyp, ny);
        std::cout << std::setprecision(6) << "Mesh " << nx << " x " << ny << ", rx = " << rx << ", ry = " << ry
                  << (mesh.uniform() ? " (uniform)" : " (stretched)")
                  << "; dx in [" << xr.first << ", " << xr.second << "], dy in [" << yr.first << ", "
                  << yr.second << "]\n";
    }
    const Field zero(ny + 2, std::vector<double>(nx + 2, 0.0));
    Field u = zero, v = zero, p = zero, uStar = zero, vStar = zero, pPrime = zero;
    Field dU = zero, dV = zero; // velocity correction per unit pressure difference
    MomentumField aU(ny + 2, std::vector<MomentumCell>(nx + 2)), aV = aU;
    AdiSystem uEq(zero, {2, nx, 1, ny}), vEq(zero, {1, nx, 2, ny}), pEq(zero, {1, nx, 1, ny});
    AdiWorkspace work(zero, nx, ny);
    std::vector<Residual> history;
    SimpleRunTimer timer;
    timer.path = "run_metrics.json";

    const bool continuation = continuationRequested;

    std::size_t stage = 0;
    double gamma = continuation ? gammaStages.front() : fixedGamma;
    const auto announceStage = [&](int firstIteration) {
        std::cout << "Deferred correction stage " << stage + 1 << '/' << gammaStages.size()
                  << ": gamma = " << gamma << ", starts at iteration " << firstIteration << '\n';
    };
    if (continuation) announceStage(1);

    applyVelocityBC(u, v, nx, ny, lid);
    const auto assemble = [&](double weight) {
        assembleMomentum<scheme, Component::u>(aU, u, v, uEq.box, mesh, weight);
        assembleMomentum<scheme, Component::v>(aV, u, v, vEq.box, mesh, weight);
    };
    assemble(gamma);

    // Steady residuals of the ORIGINAL (unrelaxed, unsplit) equations at stage weight gamma.
    const auto evaluate = [&]() {
        double c = 0.0, m = 0.0;
        for (int j = 1; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i) updateMaxResidual(c, netFlux(u, v, j, i, mesh));
        assemble(gamma);
        checkMomentum<Component::u>(m, uEq.box, aU, u, p, mesh);
        checkMomentum<Component::v>(m, vEq.box, aV, v, p, mesh);
        return std::pair<double, double>{m, c};
    };
    const double velocityScale0 = lid != 0.0 ? std::abs(lid) : 1.0;
    const auto packAA = [&]() {
        std::vector<double> state;
        state.reserve(static_cast<std::size_t>(nx) * ny * 3);
        for (int j = 1; j <= ny; ++j) for (int i = 2; i <= nx; ++i) state.push_back(u[j][i] / velocityScale0);
        for (int j = 2; j <= ny; ++j) for (int i = 1; i <= nx; ++i) state.push_back(v[j][i] / velocityScale0);
        const double reference = p[1][1];
        for (int j = 1; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i) state.push_back((p[j][i] - reference) / (velocityScale0 * velocityScale0));
        return state;
    };
    const auto unpackAA = [&](const std::vector<double>& state) {
        std::size_t k = 0;
        for (int j = 1; j <= ny; ++j) for (int i = 2; i <= nx; ++i) u[j][i] = state[k++] * velocityScale0;
        for (int j = 2; j <= ny; ++j) for (int i = 1; i <= nx; ++i) v[j][i] = state[k++] * velocityScale0;
        for (int j = 1; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i) p[j][i] = state[k++] * velocityScale0 * velocityScale0;
        applyVelocityBC(u, v, nx, ny, lid);
    };
    SimpleAndersonAcceleration aa(aaDepth);
    int aaAccepted = 0, aaRejected = 0, aaBegin = 0;
    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        timer.iterations = iteration + 1;
        if (aaDepth > 0 && iteration == aaBegin) aa.start(packAA());
        double predicted = 0.0, pressureRelative = 0.0, referenceRelative = 0.0, otherRelative = 0.0;
        int pressureSweeps = 0;
        try {
            // Freeze outer velocity, pressure, coefficients and deferred sources.
            buildPredictor<Component::u>(uEq, aU, u, p, dU, mesh, alphaU, lid);
            buildPredictor<Component::v>(vEq, aV, v, p, dV, mesh, alphaU, lid);
            uStar = u;
            vStar = v;
            for (int sweep = 0; sweep < momentumSweeps; ++sweep) {
                uEq.cycle(uStar, work);
                vEq.cycle(vStar, work);
                timer.momentumLines += 2LL * nx + 2LL * ny - 2;
            }

            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    pEq.rhs[j][i] = -netFlux(uStar, vStar, j, i, mesh);
                    updateMaxResidual(predicted, pEq.rhs[j][i]);
                }
            }
            if (!std::isfinite(predicted)) throw std::runtime_error("Nonfinite predicted imbalance");

            pPrime = zero;
            if (predicted > 0.0) {
                factorPressure(pEq, dU, dV, mesh);
                while (pressureSweeps < maxPressureSweeps) {
                    pEq.cycle(pPrime, work);
                    ++pressureSweeps;
                    ++timer.pressureCycles;
                    timer.pressureLines += static_cast<long long>(nx) + ny;

                    // Fix the gauge by a uniform offset, without replacing the
                    // conservation equation at the reference cell.
                    const double gauge = pPrime[1][1];
                    for (int j = 1; j <= ny; ++j)
                        for (int i = 1; i <= nx; ++i) pPrime[j][i] -= gauge;

                    double reference = 0.0, other = 0.0;
                    for (int j = 1; j <= ny; ++j) {
                        for (int i = 1; i <= nx; ++i) {
                            const double r = pressureResidual(pEq, pPrime, j, i);
                            updateMaxResidual(j == 1 && i == 1 ? reference : other, r);
                        }
                    }
                    referenceRelative = reference / predicted;
                    otherRelative = other / predicted;
                    pressureRelative = std::max(referenceRelative, otherRelative);
                    if (!std::isfinite(pressureRelative))
                        throw std::runtime_error("Nonfinite pressure correction residual");
                    if (pressureRelative < pressureRelativeTolerance) break;
                }
            }
        } catch (const std::runtime_error& e) {
            timer.reason = "linear_solve_failure";
            std::cerr << "Iteration " << iteration + 1 << ": " << e.what() << '\n';
            return 1;
        }

        for (int j = 1; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i) p[j][i] += alphaP * pPrime[j][i];
        for (int j = 1; j <= ny; ++j)
            for (int i = 2; i <= nx; ++i)
                u[j][i] = uStar[j][i] - dU[j][i] * (pPrime[j][i] - pPrime[j][i - 1]);
        for (int j = 2; j <= ny; ++j)
            for (int i = 1; i <= nx; ++i)
                v[j][i] = vStar[j][i] - dV[j][i] * (pPrime[j][i] - pPrime[j - 1][i]);
        applyVelocityBC(u, v, nx, ny, lid);

        auto residualPair = evaluate(); // Current stage's unrelaxed momentum equations.
        double momentum = residualPair.first, continuity = residualPair.second;
        if (aaDepth > 0 && std::isfinite(momentum) && std::isfinite(continuity)
            && iteration + 1 == aaBegin + aaInterval) {
            const auto ordinary = packAA();
            std::vector<double> proposed;
            if (aa.propose(ordinary, proposed)) {
                unpackAA(proposed);
                const auto candidate = evaluate();
                if (std::isfinite(candidate.first) && std::isfinite(candidate.second)
                    && candidate.first < momentum * (1.0 - 1e-6)
                    && candidate.second <= std::max(1e-10, 100.0 * continuity)) {
                    momentum = candidate.first;
                    continuity = candidate.second;
                    ++aaAccepted;
                } else {
                    unpackAA(ordinary);
                    evaluate(); // Restore coefficients and deferred sources as well.
                    ++aaRejected;
                }
            }
            aaBegin = iteration + 1;
        }
        timer.momentum = momentum;
        timer.continuity = continuity;
        if (!std::isfinite(momentum) || !std::isfinite(continuity)) {
            timer.reason = "nonfinite_residual";
            std::cerr << "Nonfinite outer residual at iteration " << iteration + 1 << ".\n";
            return 1;
        }

        const bool finalStage = !continuation || stage + 1 == gammaStages.size();
        const double activeTolerance = finalStage ? tolerance : stageTolerance;
        const bool stageMet = momentum < activeTolerance && continuity < activeTolerance;
        if (iteration == 0 || (iteration + 1) % logInterval == 0 || stageMet) {
            history.push_back({iteration + 1, momentum, continuity});
            const char* pressureStatus = pressureSweeps == 0 ? "skipped"
                : (pressureRelative < pressureRelativeTolerance ? "target" : "cap");
            std::cout << std::scientific << std::setprecision(16) << "Iteration " << iteration + 1
                      << ": momentum residual = " << momentum << ", continuity residual = " << continuity
                      << ", inner sweeps = " << pressureSweeps
                      << ", pressure relative residual = " << pressureRelative
                      << ", reference relative residual = " << referenceRelative
                      << ", other relative residual = " << otherRelative
                      << ", pressure stop = " << pressureStatus
                      << ", gamma = " << gamma
                      << ", AA accepted = " << aaAccepted << ", AA rejected = " << aaRejected << '\n';
        }
        if (probeInterval > 0 && (iteration + 1) % std::max(1, probeInterval) == 0) {
            const int j = ny - ny / 4, i = nx / 2;
            const double velocityScale = lid != 0.0 ? std::abs(lid) : 1.0;
            const double uProbe = 0.5 * (u[j][i] + u[j][i + 1]) / velocityScale;
            const double vProbe = 0.5 * (v[j][i] + v[j + 1][i]) / velocityScale;
            std::cout << "probe " << iteration + 1 << ' ' << uProbe << ' ' << vProbe << '\n';
        }
        if (stageMet) {
            if (finalStage) {
                timer.converged = true;
                timer.reason = "target_met";
                break;
            }
            if (iteration + 1 < maxIterations) {
                ++stage;
                gamma = gammaStages[stage];
                // Keep u, v and p; rebuild the deferred source before the next predictor.
                assemble(gamma);
                aa.clear(); // Different gamma = different map; drop the history.
                aaBegin = iteration + 1;
                announceStage(iteration + 2);
            }
        }
    }

    if (!timer.converged) {
        timer.reason = "iteration_guard";
        std::cerr << "Reached " << maxIterations << " iterations without convergence"
                  << " (gamma = " << gamma << ").\n";
        return 1;
    }
    constexpr const char* schemeName = scheme == Scheme::quick ? "quick"
                                      : scheme == Scheme::minmod ? "minmod"
                                      : scheme == Scheme::cds ? "cds" : "vanleer";
    if (!writeTecplot(schemeName, mesh, lid, u, v, history)) {
        timer.reason = "tecplot_write_failure";
        return 1;
    }
    return 0;
}

} // namespace simple_adi
