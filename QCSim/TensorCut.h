#pragma once

#include <Eigen/Core>
#include <functional>
#include <vector>

namespace QC::TensorNetworks
{
// A selected split, in physical chain order. The spectrum is relative to
// its largest value so comparisons are independent of MPO scale storage.
struct TensorCut
{
    Eigen::Index bond, rows, cols, numericalRank, retainedRank;
    double discardedWeight, firstOmitted, gap;
};

using TensorCutObserver = std::function<void(const TensorCut &)>;

namespace detail
{
// Copy the callback, never a route in progress. A meeting callback may clone
// the simulator or run a second operation before the first route finishes.
struct CutObserver
{
    TensorCutObserver callback;

    CutObserver() = default;

    CutObserver(const CutObserver &other) : callback(other.callback)
    {
    }

    CutObserver &operator=(const CutObserver &other)
    {
        // The destination may be collecting tentative events. Only its
        // RoutedCuts scope can detach that buffer, including on rollback.
        callback = other.callback;
        return *this;
    }

    explicit operator bool() const noexcept
    {
        return bool(callback);
    }

    void operator()(const TensorCut &cut) const
    {
        if (pending)
            pending->push_back(cut);
        else
            callback(cut);
    }

  private:
    friend class RoutedCuts;
    std::vector<TensorCut> *pending = nullptr;
};
} // namespace detail

inline TensorCut MakeTensorCut(Eigen::Index bond, Eigen::Index rows, Eigen::Index cols, const Eigen::VectorXd &values,
                               Eigen::Index numericalRank, Eigen::Index retainedRank) noexcept
{
    if (values.size() == 0 || !(values[0] > 0.) || retainedRank <= 0 || retainedRank > values.size())
        return {};
    const double scale = values[0];
    double total = 0., tail = 0.;
    for (Eigen::Index i = values.size(); i-- > 0;)
    {
        const double v = values[i] / scale;
        total += v * v;
        if (i >= retainedRank)
            tail += v * v;
    }
    const bool full = retainedRank == values.size();
    const double omitted = full ? 0. : values[retainedRank] / scale;
    return {bond,         rows,         cols,    numericalRank,
            retainedRank, tail / total, omitted, full ? 0. : values[retainedRank - 1] / scale - omitted};
}

namespace detail
{
template <class Observer> inline void ReportTensorCut(const Observer &observer, const TensorCut &cut) noexcept
{
    if (!observer || cut.retainedRank <= 0)
        return;
    try
    {
        observer(cut);
    }
    catch (...)
    {
        // A diagnostic callback must not leave the caller between site updates.
    }
}

template <class Observer>
inline void ReportTensorCut(const Observer &observer, Eigen::Index bond, Eigen::Index rows, Eigen::Index cols,
                            const Eigen::VectorXd &values, Eigen::Index numericalRank,
                            Eigen::Index retainedRank) noexcept
{
    if (observer)
        ReportTensorCut(observer, MakeTensorCut(bond, rows, cols, values, numericalRank, retainedRank));
}

// A failed route drops its tentative cuts. A nested commit forwards its cuts
// into the enclosing route, in order, until the outermost operation commits.
class RoutedCuts
{
    CutObserver &observer;
    std::vector<TensorCut> *previous;
    std::vector<TensorCut> events;

  public:
    explicit RoutedCuts(CutObserver &cutObserver) noexcept : observer(cutObserver), previous(cutObserver.pending)
    {
        cutObserver.pending = &events;
    }

    RoutedCuts(const RoutedCuts &) = delete;

    ~RoutedCuts()
    {
        observer.pending = previous;
    }

    void Commit() noexcept
    {
        observer.pending = previous;
        for (const auto &cut : events)
            ReportTensorCut(observer, cut);
    }
};
} // namespace detail

inline void ReportTensorCut(const TensorCutObserver &observer, const TensorCut &cut) noexcept
{
    detail::ReportTensorCut(observer, cut);
}

inline void ReportTensorCut(const TensorCutObserver &observer, Eigen::Index bond, Eigen::Index rows, Eigen::Index cols,
                            const Eigen::VectorXd &values, Eigen::Index numericalRank,
                            Eigen::Index retainedRank) noexcept
{
    detail::ReportTensorCut(observer, bond, rows, cols, values, numericalRank, retainedRank);
}
} // namespace QC::TensorNetworks
