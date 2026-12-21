#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace QC
{
namespace detail
{

// The branch weight is significand * 2^exponent. Keep the image scale
// separately so the selected operator can reproduce the bounded image.
struct KrausWeight
{
    std::uint64_t significand = 0;
    int exponent = 0, imageExponent = 0;

    // The true image is the bounded image times 2^scaleExponent.
    void Set(double squaredNorm, int scaleExponent)
    {
        constexpr int precision = std::numeric_limits<double>::digits;
        imageExponent = scaleExponent;
        significand = static_cast<std::uint64_t>(std::ldexp(std::frexp(squaredNorm, &exponent), precision));
        exponent += 2 * imageExponent - precision;
    }
};

inline size_t DrawKraus(const std::vector<KrausWeight> &weights, double random)
{
    int smallestExponent = std::numeric_limits<int>::max();
    int largestExponent = std::numeric_limits<int>::min();
    for (const auto &w : weights)
        if (w.significand != 0)
        {
            smallestExponent = std::min(smallestExponent, w.exponent);
            largestExponent = std::max(largestExponent, w.exponent);
        }
    if (largestExponent == std::numeric_limits<int>::min())
        throw std::domain_error("No Kraus operator has any probability on this state");

    // Each computed weight and the draw are dyadic. Compare the cumulative weight with
    // random * total in base 2^16, exactly for those values. Floating addition would discard
    // a tiny interval beside a large one and could move a draw across their shared boundary.
    constexpr int precision = std::numeric_limits<double>::digits;
    int drawExponent = 0;
    const double fraction = std::frexp(std::min(1., std::max(0., random)), &drawExponent);
    const auto draw = static_cast<std::uint64_t>(std::ldexp(fraction, precision));
    drawExponent -= precision;
    const int low = smallestExponent + drawExponent;
    const int high = largestExponent + precision + std::numeric_limits<size_t>::digits;
    using Digits = std::vector<std::uint16_t>;
    Digits threshold((high - low) / 16 + 2), cumulative(threshold.size());
    const auto addProduct = [&](Digits &sum, const KrausWeight &w, std::uint64_t multiplier, int bitOffset) {
        for (std::uint64_t x = w.significand; x; x >>= 16, bitOffset += 16)
        {
            int bit = w.exponent + bitOffset - low;
            for (std::uint64_t y = multiplier; y; y >>= 16, bit += 16)
            {
                std::uint64_t carry = ((x & 0xffffu) * (y & 0xffffu)) << (bit % 16);
                for (size_t pos = static_cast<size_t>(bit / 16); carry; ++pos)
                {
                    carry += sum[pos];
                    sum[pos] = static_cast<std::uint16_t>(carry);
                    carry >>= 16;
                }
            }
        }
    };
    for (const auto &w : weights)
        addProduct(threshold, w, draw, drawExponent);
    size_t chosen = 0;
    for (size_t k = 0; k < weights.size(); ++k)
    {
        const auto &w = weights[k];
        if (w.significand == 0)
            continue;
        chosen = k;
        addProduct(cumulative, w, 1, 0);
        if (std::lexicographical_compare(threshold.rbegin(), threshold.rend(), cumulative.rbegin(), cumulative.rend()))
            break;
    }
    return chosen;
}

} // namespace detail
} // namespace QC
