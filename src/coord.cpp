#include "fp_guard.h"
#include <R_ext/Error.h>
#include <algorithm>
#include <cmath>
#include <vector>

// The dictionary uses compressed sparse columns. Samples are contiguous in both dense arrays.
struct SparseDictionary {
    const int *offsets;
    const int *rows;
    const double *weights;
};

static void project_residual(const SparseDictionary &dict, int column, int samples,
                             const double *residual, std::vector<double> &projection)
{
    std::fill(projection.begin(), projection.end(), 0.0);
    for (int k = dict.offsets[column]; k < dict.offsets[column + 1]; ++k) {
        const double *row = residual + samples * dict.rows[k];
        const double weight = dict.weights[k];
        for (int i = 0; i < samples; ++i) {
            projection[i] += row[i] * weight;
        }
    }
}

static void update_residual(const SparseDictionary &dict, int column, int samples,
                            double *residual, const double *step)
{
    for (int k = dict.offsets[column]; k < dict.offsets[column + 1]; ++k) {
        double *row = residual + samples * dict.rows[k];
        const double weight = dict.weights[k];
        for (int i = 0; i < samples; ++i) {
            row[i] -= step[i] * weight;
        }
    }
}

extern "C" void solvecd(int * /* n_rows */, int *n_columns, int *n_samples,
                        int *offsets, int *rows, double *weights, double *residual,
                        double *coefficients, int *reverse, int *iterations,
                        double *tolerance) try
{
    const SparseDictionary dict = {offsets, rows, weights};
    const int columns = *n_columns;
    const int samples = *n_samples;
    std::vector<double> inverse_norm_sq(columns);
    std::vector<double> projection(samples);
    std::vector<double> step(samples);
    std::vector<char> active(columns, 1);

    for (int j = 0; j < columns; ++j) {
        double norm_sq = 0.0;
        for (int k = offsets[j]; k < offsets[j + 1]; ++k) {
            norm_sq += weights[k] * weights[k];
        }
        inverse_norm_sq[j] = 1.0 / norm_sq;
    }

    // Only full sweeps can reactivate columns and establish convergence.
    for (int iter = 0; iter < *iterations; ++iter) {
        double max_step = 0.0;
        const bool full_sweep = iter % 10 == 0;
        for (int pos = 0; pos < columns; ++pos) {
            const int j = *reverse ? columns - 1 - pos : pos;
            if (!full_sweep && !active[j]) continue;

            project_residual(dict, j, samples, residual, projection);
            double *coef = coefficients + j * samples;
            bool any_positive = false;
            bool changed = false;
            for (int i = 0; i < samples; ++i) {
                const double delta = std::max(-coef[i], projection[i] * inverse_norm_sq[j]);
                if (delta != 0.0) changed = true;
                max_step = std::max(max_step, std::abs(delta));
                step[i] = delta;
                coef[i] += delta;
                any_positive |= coef[i] > 0.0;
            }
            active[j] = any_positive;
            if (changed) {
                update_residual(dict, j, samples, residual, step.data());
            }
        }
        if (full_sweep && max_step < *tolerance) {
            *iterations = iter + 1;
            return;
        }
    }
} catch (...) {
    Rf_error("Sparse NNLS initialization failed.");
}
