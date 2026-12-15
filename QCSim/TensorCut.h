#pragma once

#include <Eigen/Core>
#include <functional>

namespace QC::TensorNetworks
{
// A two-site split, in physical chain order. The spectrum is relative to
// its largest value so comparisons are independent of MPO scale storage.
struct TensorCut
{
    Eigen::Index bond, rows, cols, numericalRank, retainedRank;
    double discardedWeight, firstOmitted, gap;
};

using TensorCutObserver = std::function<void(const TensorCut &)>;

inline void ReportTensorCut(const TensorCutObserver &observer, Eigen::Index bond, Eigen::Index rows, Eigen::Index cols,
                            const Eigen::VectorXd &values, Eigen::Index numericalRank, Eigen::Index retainedRank) noexcept
{
    if (!observer || values.size() == 0 || !(values[0] > 0.) || retainedRank <= 0 || retainedRank > values.size())
        return;
    const double scale = values[0];
    double total = 0., tail = 0.;
    for (Eigen::Index i = values.size(); i-- > 0;)
    {
        const double v = values[i] / scale;
        total += v * v;
        if (i >= retainedRank)
            tail += v * v;
    }
    const double omitted = retainedRank == values.size() ? 0. : values[retainedRank] / scale;
    try
    {
        observer({bond, rows, cols, numericalRank, retainedRank, tail / total, omitted,
                  values[retainedRank - 1] / scale - omitted});
    }
    catch (...)
    {
        // A diagnostic callback must not leave the caller between site updates.
    }
}
} // namespace QC::TensorNetworks
