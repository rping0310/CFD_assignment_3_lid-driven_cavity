#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

// Type-II Anderson mixing for a generic fixed-point map. The caller must
// validate every proposed state with the ORIGINAL nonlinear equations.
class SimpleAndersonAcceleration {
    using Vector = std::vector<double>;
    int depth_;
    Vector start_;
    std::vector<Vector> values_, defects_;
    static double dot(const Vector& a, const Vector& b) {
        double sum = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
        return sum;
    }
public:
    explicit SimpleAndersonAcceleration(int depth) : depth_(depth) {}
    void start(Vector state) { start_ = std::move(state); }
    void clear() { values_.clear(); defects_.clear(); }
    bool propose(const Vector& current, Vector& proposed) {
        if (depth_ <= 0 || start_.size() != current.size()) return false;
        Vector defect(current.size());
        for (std::size_t i = 0; i < current.size(); ++i) defect[i] = current[i] - start_[i];
        values_.push_back(current);
        defects_.push_back(std::move(defect));
        if (values_.size() > static_cast<std::size_t>(depth_ + 1)) {
            values_.erase(values_.begin());
            defects_.erase(defects_.begin());
        }
        const int m = static_cast<int>(values_.size()) - 1;
        if (m == 0) return false;
        std::vector<Vector> df(m, Vector(current.size()));
        for (int k = 0; k < m; ++k)
            for (std::size_t i = 0; i < current.size(); ++i)
                df[k][i] = defects_[k+1][i] - defects_[k][i];
        std::vector<Vector> matrix(m, Vector(m + 1));
        double scale = 0.0;
        for (int k = 0; k < m; ++k) scale = std::max(scale, dot(df[k], df[k]));
        if (!(scale > 0.0) || !std::isfinite(scale)) return false;
        for (int k = 0; k < m; ++k) {
            for (int l = 0; l < m; ++l) matrix[k][l] = dot(df[k], df[l]) / scale;
            matrix[k][k] += 1e-10; // Relative Tikhonov regularization.
            matrix[k][m] = dot(df[k], defects_.back()) / scale;
        }
        for (int k = 0; k < m; ++k) {
            int pivot = k;
            for (int l = k+1; l < m; ++l)
                if (std::abs(matrix[l][k]) > std::abs(matrix[pivot][k])) pivot = l;
            std::swap(matrix[k], matrix[pivot]);
            if (std::abs(matrix[k][k]) < 1e-14) return false;
            for (int l = k+1; l < m; ++l) {
                const double ratio = matrix[l][k] / matrix[k][k];
                for (int t = k; t <= m; ++t) matrix[l][t] -= ratio * matrix[k][t];
            }
        }
        Vector gamma(m);
        for (int k = m-1; k >= 0; --k) {
            double rhs = matrix[k][m];
            for (int l = k+1; l < m; ++l) rhs -= matrix[k][l] * gamma[l];
            gamma[k] = rhs / matrix[k][k];
        }
        double magnitude = 0.0;
        for (double value : gamma) {
            if (!std::isfinite(value)) return false;
            magnitude += std::abs(value);
        }
        const double damping = magnitude > 50.0 ? 50.0 / magnitude : 1.0;
        proposed = current;
        for (int k = 0; k < m; ++k)
            for (std::size_t i = 0; i < current.size(); ++i)
                proposed[i] -= damping * gamma[k] * (values_[k+1][i] - values_[k][i]);
        return std::all_of(proposed.begin(), proposed.end(), [](double v) { return std::isfinite(v); });
    }
};
