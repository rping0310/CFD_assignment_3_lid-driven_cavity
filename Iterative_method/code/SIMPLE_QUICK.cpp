#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using Field = std::vector<std::vector<double>>;

struct Residual {
    double continuity;
    double momentum;
};

int main() {
    // 0. Read the grid size and initialize fields.
    int nx = 0, ny = 0;
    double U = 0.0;
    std::cout << "Enter nx ny U: ";
    if (!(std::cin >> nx >> ny >> U) || nx <= 0 || ny <= 0 || !std::isfinite(U)) {
        std::cerr << "Enter positive integers for nx and ny and a finite lid velocity U.\n";
        return 1;
    }

    const double dx = 1.0 / nx;
    const double dy = 1.0 / ny;
    constexpr double rho = 1.0;
    constexpr double mu = 1.0;
    constexpr double alphaU = 0.6; // Velocity under-relaxation for both u and v.
    constexpr double tolerance = 1e-8; // Absolute tolerance for both residuals.
    constexpr int maxIterations = 10000000;
    std::vector<Residual> residual_history;

    const Field zeroField(ny + 2, std::vector<double>(nx + 2, 0.0));
    Field u = zeroField, v = zeroField, p = zeroField;
    Field uStar = zeroField, vStar = zeroField, pPrime = zeroField;
    Field Su = zeroField, Sv = zeroField; // Explicit upwind-to-QUICK convection corrections.

    // 1. Apply velocity boundary conditions.
    for (int j = 1; j <= ny; ++j) {
        u[j][1] = 0.0;
        v[j][0] = -v[j][1];
        u[j][nx + 1] = 0.0;
        v[j][nx + 1] = -v[j][nx];
    }

    for (int i = 1; i <= nx; ++i) {
        v[1][i] = 0.0;
        u[0][i] = -u[1][i];
        v[ny + 1][i] = 0.0;
        u[ny + 1][i] = 2.0 * U - u[ny][i];
    }

    // 2. Assemble momentum coefficients.
    const double Dx = mu * dy / dx; // East and west diffusion.
    const double Dy = mu * dx / dy; // North and south diffusion.
    const double pseudoDiag = 10.0 * (Dx + Dy); // Implicit pseudo-time diagonal B.
    Field AeU = zeroField, AwU = zeroField, AnU = zeroField;
    Field AsU = zeroField, ApU = zeroField;
    Field AeV = zeroField, AwV = zeroField, AnV = zeroField;
    Field AsV = zeroField, ApV = zeroField;

    // (dj, di) points from P to its neighbor; F is positive out of P.
    const auto deferredFace = [](const Field& phi, int j, int i, int dj, int di,
                                 double F, int lastJ, int lastI) {
        if (F == 0.0) return 0.0;
        const int sign = F > 0.0 ? 1 : -1;
        const int uj = F > 0.0 ? j : j + dj; // Upwind node.
        const int ui = F > 0.0 ? i : i + di;
        const int jj = uj - sign * dj, ii = ui - sign * di; // Second upwind node.
        if (jj < 1 || jj > lastJ || ii < 1 || ii > lastI) return 0.0;

        // QUICK face value minus first-order upwind on a uniform grid.
        const double upwind = phi[uj][ui];
        const double secondUpwind = phi[jj][ii];
        const double downwind = phi[uj + sign * dj][ui + sign * di];
        const double correction = ((upwind - secondUpwind) + 3.0 * (downwind - upwind)) / 8.0;
        return -F * correction; // Move the extra outward convective flux to the RHS.
    };
    const auto assembleMomentumCoefficients = [&]() {
        // u-momentum: interpolate advecting velocities to the u-control-volume faces.
        for (int j = 1; j <= ny; ++j) {
            for (int i = 2; i <= nx; ++i) {
                const double Fe = rho * 0.5 * (u[j][i] + u[j][i + 1]) * dy;
                const double Fw = rho * 0.5 * (u[j][i - 1] + u[j][i]) * dy;
                const double Fn = rho * 0.5 * (v[j + 1][i - 1] + v[j + 1][i]) * dx;
                const double Fs = rho * 0.5 * (v[j][i - 1] + v[j][i]) * dx;

                Su[j][i] = deferredFace(u, j, i, 0, 1, Fe, ny, nx + 1)
                         + deferredFace(u, j, i, 0, -1, -Fw, ny, nx + 1)
                         + deferredFace(u, j, i, 1, 0, Fn, ny, nx + 1)
                         + deferredFace(u, j, i, -1, 0, -Fs, ny, nx + 1);
                AeU[j][i] = Dx + std::max(-Fe, 0.0);
                AwU[j][i] = Dx + std::max( Fw, 0.0);
                AnU[j][i] = Dy + std::max(-Fn, 0.0);
                AsU[j][i] = Dy + std::max( Fs, 0.0);
                ApU[j][i] = AeU[j][i] + AwU[j][i] + AnU[j][i] + AsU[j][i]
                           + (Fe - Fw + Fn - Fs);
            }
        }

        // v-momentum: use the faces of the v-control volume instead.
        for (int j = 2; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const double Fe = rho * 0.5 * (u[j - 1][i + 1] + u[j][i + 1]) * dy;
                const double Fw = rho * 0.5 * (u[j - 1][i] + u[j][i]) * dy;
                const double Fn = rho * 0.5 * (v[j][i] + v[j + 1][i]) * dx;
                const double Fs = rho * 0.5 * (v[j - 1][i] + v[j][i]) * dx;

                Sv[j][i] = deferredFace(v, j, i, 0, 1, Fe, ny + 1, nx)
                         + deferredFace(v, j, i, 0, -1, -Fw, ny + 1, nx)
                         + deferredFace(v, j, i, 1, 0, Fn, ny + 1, nx)
                         + deferredFace(v, j, i, -1, 0, -Fs, ny + 1, nx);
                AeV[j][i] = Dx + std::max(-Fe, 0.0);
                AwV[j][i] = Dx + std::max( Fw, 0.0);
                AnV[j][i] = Dy + std::max(-Fn, 0.0);
                AsV[j][i] = Dy + std::max( Fs, 0.0);
                ApV[j][i] = AeV[j][i] + AwV[j][i] + AnV[j][i] + AsV[j][i]
                           + (Fe - Fw + Fn - Fs);
            }
        }
    };
    assembleMomentumCoefficients();

    Field massImbalance = zeroField;
    Field pE = zeroField, pW = zeroField, pN = zeroField, pS = zeroField, pDiag = zeroField;
    constexpr double pressureRelativeTolerance = 0.05;
    constexpr double omega = 1.9; // SOR factor for the pressure-correction inner loop.
    constexpr int maxPressureSweeps = 400;
    const auto updateMaxResidual = [](double& maximum, double residual) {
        // Do not let std::max silently ignore a NaN.
        maximum = std::isfinite(residual) ? std::max(maximum, std::abs(residual))
                                         : std::numeric_limits<double>::infinity();
    };

    bool converged = false;
    bool intermediateSaved = false;
    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        // 3. One momentum predictor sweep using the current u, v and p.
        for (int j = 1; j <= ny; ++j) {
            for (int i = 2; i <= nx; ++i) {
                const double uHat = (
                    AeU[j][i] * u[j][i + 1] +
                    AwU[j][i] * u[j][i - 1] +
                    AnU[j][i] * u[j + 1][i] +
                    AsU[j][i] * u[j - 1][i] -
                    (p[j][i] - p[j][i - 1]) * dy +
                    Su[j][i] + pseudoDiag * u[j][i]
                ) / (ApU[j][i] + pseudoDiag);
                uStar[j][i] = (1.0 - alphaU) * u[j][i] + alphaU * uHat;
            }
        }

        for (int j = 2; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const double vHat = (
                    AeV[j][i] * v[j][i + 1] +
                    AwV[j][i] * v[j][i - 1] +
                    AnV[j][i] * v[j + 1][i] +
                    AsV[j][i] * v[j - 1][i] -
                    (p[j][i] - p[j - 1][i]) * dx +
                    Sv[j][i] + pseudoDiag * v[j][i]
                ) / (ApV[j][i] + pseudoDiag);
                vStar[j][i] = (1.0 - alphaU) * v[j][i] + alphaU * vHat;
            }
        }

        // 4. Apply predicted velocity boundary conditions.
        for (int j = 1; j <= ny; ++j) {
            uStar[j][1] = 0.0;
            vStar[j][0] = -vStar[j][1];
            uStar[j][nx + 1] = 0.0;
            vStar[j][nx + 1] = -vStar[j][nx];
        }

        for (int i = 1; i <= nx; ++i) {
            vStar[1][i] = 0.0;
            uStar[0][i] = -uStar[1][i];
            vStar[ny + 1][i] = 0.0;
            uStar[ny + 1][i] = 2.0 * U - uStar[ny][i];
        }

        // 5. Calculate the net outward volume flow rate per pressure cell.
        double maxPredictedImbalance = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                massImbalance[j][i] = (uStar[j][i + 1] - uStar[j][i]) * dy
                                    + (vStar[j + 1][i] - vStar[j][i]) * dx;
                updateMaxResidual(maxPredictedImbalance, massImbalance[j][i]);
            }
        }

        // 6. Solve the pressure correction to a relative imbalance tolerance.
        if (!std::isfinite(maxPredictedImbalance)) {
            std::cerr << "Non-finite predicted imbalance at iteration " << iteration + 1 << '\n';
            return 1;
        }
        int innerSweeps = 0;
        pPrime = zeroField; // Start each SIMPLE pressure-correction solve from zero.
        if (maxPredictedImbalance > 0.0) {
            for (int j = 1; j <= ny; ++j) {
                for (int i = 1; i <= nx; ++i) {
                    pE[j][i] = (i < nx) ? alphaU * dy * dy / (ApU[j][i + 1] + pseudoDiag) : 0.0;
                    pW[j][i] = (i > 1)  ? alphaU * dy * dy / (ApU[j][i]     + pseudoDiag) : 0.0;
                    pN[j][i] = (j < ny) ? alphaU * dx * dx / (ApV[j + 1][i] + pseudoDiag) : 0.0;
                    pS[j][i] = (j > 1)  ? alphaU * dx * dx / (ApV[j][i]     + pseudoDiag) : 0.0;
                    pDiag[j][i] = pE[j][i] + pW[j][i] + pN[j][i] + pS[j][i];
                }
            }
            const auto neighborSum = [&](int j, int i) {
                return pE[j][i] * pPrime[j][i + 1] + pW[j][i] * pPrime[j][i - 1]
                     + pN[j][i] * pPrime[j + 1][i] + pS[j][i] * pPrime[j - 1][i];
            };
            while (true) {
                ++innerSweeps;
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx; ++i) {
                        const double pGS = (neighborSum(j, i) - massImbalance[j][i]) / pDiag[j][i];
                        pPrime[j][i] += omega * (pGS - pPrime[j][i]);
                    }
                }

                // All cells participate in SOR; fix the gauge after the sweep.
                const double gauge = pPrime[1][1];
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx; ++i) pPrime[j][i] -= gauge;
                }

                // Evaluate all equations, including the reference cell, after a full sweep.
                double maxCorrectedImbalance = 0.0;
                for (int j = 1; j <= ny; ++j) {
                    for (int i = 1; i <= nx; ++i) {
                        const double bNew = pDiag[j][i] * pPrime[j][i] - neighborSum(j, i)
                                          + massImbalance[j][i];
                        updateMaxResidual(maxCorrectedImbalance, bNew);
                    }
                }
                const double relativeResidual = maxCorrectedImbalance / maxPredictedImbalance;
                if (relativeResidual < pressureRelativeTolerance) break;
                if (!std::isfinite(relativeResidual)) {
                    std::cerr << "Pressure correction failed at iteration " << iteration + 1
                              << ", sweep " << innerSweeps << ", relative residual = " << relativeResidual << '\n';
                    return 1;
                }
              
                if (innerSweeps >= maxPressureSweeps) {
                    break;
                }
                
            }
        }

        // 7. Update pressure using the pressure correction.
        constexpr double alphaP = 0.3;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                p[j][i] += alphaP * pPrime[j][i];
            }
        }

        // Correct interior u faces; leave wall-normal boundary values unchanged.
        for (int j = 1; j <= ny; ++j) {
            for (int i = 2; i <= nx; ++i) {
                u[j][i] = uStar[j][i] - (alphaU * dy / (ApU[j][i] + pseudoDiag))
                        * (pPrime[j][i] - pPrime[j][i - 1]);
            }
        }

        // Correct interior v faces.
        for (int j = 2; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                v[j][i] = vStar[j][i] - (alphaU * dx / (ApV[j][i] + pseudoDiag))
                        * (pPrime[j][i] - pPrime[j - 1][i]);
            }
        }

        // 8. Reapply velocity boundary conditions.
        for (int j = 1; j <= ny; ++j) {
            u[j][1] = 0.0;
            v[j][0] = -v[j][1];
            u[j][nx + 1] = 0.0;
            v[j][nx + 1] = -v[j][nx];
        }

        for (int i = 1; i <= nx; ++i) {
            v[1][i] = 0.0;
            u[0][i] = -u[1][i];
            v[ny + 1][i] = 0.0;
            u[ny + 1][i] = 2.0 * U - u[ny][i];
        }

        double continuityResidual = 0.0;
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const double imbalance = (u[j][i + 1] - u[j][i]) * dy
                                       + (v[j + 1][i] - v[j][i]) * dx;
                updateMaxResidual(continuityResidual, imbalance);
            }
        }

        // Reassemble with corrected velocities for the residual and next iteration.
        assembleMomentumCoefficients();
        double momentumResidual = 0.0;
        // Evaluate the original steady momentum equations, without pseudo-time terms.
        for (int j = 1; j <= ny; ++j) {
            for (int i = 2; i <= nx; ++i) {
                const double residualU = AeU[j][i] * u[j][i + 1]
                                       + AwU[j][i] * u[j][i - 1]
                                       + AnU[j][i] * u[j + 1][i]
                                       + AsU[j][i] * u[j - 1][i]
                                       - (p[j][i] - p[j][i - 1]) * dy
                                       + Su[j][i] - ApU[j][i] * u[j][i];
                updateMaxResidual(momentumResidual, residualU);
            }
        }
        for (int j = 2; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                const double residualV = AeV[j][i] * v[j][i + 1]
                                       + AwV[j][i] * v[j][i - 1]
                                       + AnV[j][i] * v[j + 1][i]
                                       + AsV[j][i] * v[j - 1][i]
                                       - (p[j][i] - p[j - 1][i]) * dx
                                       + Sv[j][i] - ApV[j][i] * v[j][i];
                updateMaxResidual(momentumResidual, residualV);
            }
        }

        residual_history.push_back({continuityResidual, momentumResidual});
        std::cout << "Iteration " << iteration + 1
                  << ": momentum residual = " << momentumResidual
                  << ", continuity residual = " << continuityResidual
                  << ", inner sweeps = " << innerSweeps << '\n';
        if (!std::isfinite(continuityResidual) || !std::isfinite(momentumResidual)) {
            std::cerr << "Non-finite residual at iteration " << iteration + 1 << ".\n";
            return 1;
        }
        if (!intermediateSaved && continuityResidual < 1e-6 && momentumResidual < 1e-6) {
            const std::string mesh = std::to_string(nx) + "x" + std::to_string(ny);
            std::ostringstream name;
            name << "quick_deferred_" << mesh << "_v_Re=" << rho * std::abs(U) / mu << "_tol1e-6.plt";
            std::filesystem::create_directories("results");
            std::ofstream out(std::filesystem::path("results") / name.str());
            if (!out) { std::cerr << "Cannot open intermediate output.\n"; return 1; }
            out << "VARIABLES = \"x\", \"y\", \"velocity\", \"U\", \"V\", \"Iteration\", \"Momentum Residual\", \"Continuity Residual\"\n"
                << "ZONE T=\"" << mesh << " mesh tol=1e-6\", I=" << nx << ", J=" << ny << ", F=POINT\n";
            for (int j = 1; j <= ny; ++j) for (int i = 1; i <= nx; ++i) {
                const double uc = 0.5 * (u[j][i] + u[j][i + 1]);
                const double vc = 0.5 * (v[j][i] + v[j + 1][i]);
                out << std::fixed << std::setprecision(8) << (i - 0.5) * dx << '\t' << (j - 0.5) * dy << '\t'
                    << std::scientific << std::setprecision(12) << std::hypot(uc, vc) << '\t' << uc << '\t' << vc << "\t0\t0\t0\n";
            }
            out << "ZONE T=\"Residual History\", I=" << residual_history.size() << ", F=POINT\n";
            for (std::size_t k = 0; k < residual_history.size(); ++k)
                out << "0\t0\t0\t0\t0\t" << k + 1 << '\t' << residual_history[k].momentum << '\t' << residual_history[k].continuity << '\n';
            out.close();
            if (!out) { std::cerr << "Failed to write intermediate output.\n"; return 1; }
            intermediateSaved = true;
            std::cout << "Saved intermediate tol=1e-6: results/" << name.str() << '\n';
        }
        if (continuityResidual < tolerance && momentumResidual < tolerance) {
            converged = true;
            break;
        }
    }

    if (!converged) {
        std::cerr << "Reached " << maxIterations << " iterations without convergence.\n";
        return 1;
    }
    // Post-processing: two POINT zones share a variable list; unused columns are zero.
    const std::string mesh = std::to_string(nx) + "x" + std::to_string(ny);
    const double Re = rho * std::abs(U) / mu; // Unit cavity length.
    std::ostringstream name;
    name << "quick_deferred_" << mesh << "_v_Re=" << Re << ".plt";
    const std::filesystem::path outputDir = "results";
    std::error_code ec;
    std::filesystem::create_directories(outputDir, ec);
    if (ec) {
        std::cerr << "Cannot create results directory: " << ec.message() << '\n';
        return 1;
    }
    const std::string filename = (outputDir / name.str()).generic_string();
    std::ofstream vFile(filename);
    if (!vFile) {
        std::cerr << "Cannot open " << filename << " for writing.\n";
        return 1;
    }

    vFile << "VARIABLES = \"x\", \"y\", \"velocity\", \"U\", \"V\", "
             "\"Iteration\", \"Momentum Residual\", \"Continuity Residual\"\n"
              << "ZONE T=\"" << mesh << " mesh\", I=" << nx << ", J=" << ny << ", F=POINT\n";

    for (int j = 1; j <= ny; ++j) {
        const double y = (j - 0.5) * dy;
        for (int i = 1; i <= nx; ++i) {
            const double x = (i - 0.5) * dx;
            const double uCenter = 0.5 * (u[j][i] + u[j][i + 1]);
            const double vCenter = 0.5 * (v[j][i] + v[j + 1][i]);
            const double velocity = std::hypot(uCenter, vCenter);

            vFile << std::fixed << std::setprecision(8) << x << '\t' << y << '\t'
                      << std::scientific << std::setprecision(12) << velocity << '\t'
                      << uCenter << '\t' << vCenter << "\t0\t0\t0\n";
        }
    }

    vFile << "ZONE T=\"Residual History\", I=" << residual_history.size() << ", F=POINT\n";
    for (std::size_t k = 0; k < residual_history.size(); ++k) {
        const Residual& r = residual_history[k];
        vFile << "0\t0\t0\t0\t0\t" << k + 1 << '\t' << r.momentum << '\t' << r.continuity << '\n';
    }

    vFile.close();
    if (!vFile) {
        std::cerr << "Failed to write " << filename << ".\n";
        return 1;
    }
    std::cout << "Re = " << Re << '\n';
    std::cout << "Wrote " << filename << '\n';
}
