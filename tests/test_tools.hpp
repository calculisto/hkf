#pragma once
#include <calculisto/finite_difference/finite_difference.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ostream>
#include <tuple>
#include <type_traits>

// Whether CALL, an expression in x, compiles for an argument x of type T:
// the lambda's return type makes an invalid call a substitution failure.
#define CALCULISTO_HKF_ACCEPTS(T, ...)                                       \
    std::is_invocable_v <                                                    \
          decltype (                                                         \
              [] (auto const& x) -> decltype (__VA_ARGS__)                   \
              { return __VA_ARGS__; }                                        \
          )                                                                  \
        , T const&                                                           \
    >

    namespace
calculisto::thermodynamics::hkf::tests
{
// The result of the comparison of a derivative with a central finite
// difference: true if they differ by at most the tolerance. Printed by
// doctest when a check fails.
    template <class T>
    struct
derivative_check_t
{
        T
    derivative;
        T
    finite_difference;
        T
    tolerance;
        explicit
    operator bool () const
    {
            using std::abs;
        return abs (derivative - finite_difference) <= tolerance;
    }
};
    template <class T>
    std::ostream&
operator << (std::ostream& out, derivative_check_t <T> const& check)
{
    return out
        << "{ derivative: " << check.derivative
        << ", finite difference: " << check.finite_difference
        << ", tolerance: " << check.tolerance
        << " }"
    ;
}
    namespace
detail
{
    // The noise of F along its argument Index at x: the largest second
    // difference at a step of 4 ulps of the argument (where the curvature
    // contributes nothing), over 17 points around x (F evaluated once at each
    // of the 19 points involved), divided by 4 (a second difference of values
    // off by at most s is off by at most 4 s); plus the rounding of the value
    // itself, invisible to the second differences where F changes by less
    // than an ulp over 4 ulps of its argument.
        template <std::size_t Index, class... X>
        auto
    noise (auto const& F, std::tuple <X...> const& x)
    {
            using std::abs, std::max;
            auto const
        value = std::apply (F, x);
            using
        result_t = std::remove_cvref_t <decltype (value)>;
            constexpr auto
        epsilon = std::numeric_limits <result_t>::epsilon ();
            auto const
        x_i = std::get <Index> (x);
            using
        argument_t = std::tuple_element_t <Index, std::tuple <X...>>;
            auto const
        delta = 4 * std::numeric_limits <argument_t>::epsilon () * abs (x_i);
            auto
        at = [&] (auto const& y)
        {
                auto
            shifted = x;
            std::get <Index> (shifted) = y;
            return std::apply (F, shifted);
        };
            std::array <result_t, 19>
        values {};
        for (auto k = std::size_t {}; k < values.size (); ++k)
        {
            values [k] = at (x_i + (static_cast <argument_t> (k) - 9) * delta);
        }
            auto
        largest = result_t {};
        for (auto k = std::size_t { 1 }; k + 1 < values.size (); ++k)
        {
            largest = max (
                  largest
                , abs (values [k + 1] - 2 * values [k] + values [k - 1])
            );
        }
        return largest / 4 + epsilon * abs (value);
    }
} // namespace detail

// Half a unit of the last of the significant digits of v, as printed (e.g.
// by SUPCRT92, with 6): the largest rounding error of a printed value. Zero
// for zero, which is printed exactly.
    inline double
half_unit (double v, int digits = 6)
{
        using std::abs, std::floor, std::log10, std::pow;
    if (v == 0)
    {
        return 0;
    }
    return 0.5 * pow (10., floor (log10 (abs (v))) - (digits - 1));
}

// Compares the derivative D of F with respect to its argument Index with a
// central finite difference of F, at the arguments x (that argument nonzero).
// The step, h = epsilon^(1/3) |x| rounded to a power of 2 (so that x + h and
// x - h are exact), balances the truncation error of the difference (h^2) and
// its rounding error (1 / h). The tolerance comes from the noise, not from a
// fixed relative error, so that it holds where the derivative crosses zero:
// the truncation error is bounded by |D (h) - D (2 h)| (Richardson: three
// times that of D (h)); the rounding errors by the noise of F, divided by h,
// and that of D, both measured at x (detail::noise), times 8. On 60,000
// random points of the three dielectric models, 3.6 is the largest factor
// the correct derivatives need, and a relative error of 1e-9 of a derivative
// needs from 17 to 358.
    template <std::size_t Index = 0>
    auto
check_derivative (auto const& F, auto const& D, auto const&... x)
{
        using std::abs, std::cbrt, std::exp2, std::log2, std::round;
        using calculisto::finite_difference::central_finite_difference;
        auto const
    arguments = std::tuple <std::remove_cvref_t <decltype (x)>...> { x... };
        auto const
    x_i = std::get <Index> (arguments);
        using
    argument_t = std::remove_cvref_t <decltype (x_i)>;
        auto const
    h = exp2 (round (log2 (
        cbrt (std::numeric_limits <argument_t>::epsilon ()) * abs (x_i)
    )));
        auto const
    d_h = central_finite_difference <Index> (F, h, x...);
        auto const
    d_2h = central_finite_difference <Index> (F, 2 * h, x...);
        auto const
    derivative = std::apply (D, arguments);
        using
    result_t = std::common_type_t <decltype (d_h), decltype (derivative)>;
    return derivative_check_t <result_t> {
          derivative
        , d_h
        , abs (d_h - d_2h)
        + 8 * (
              detail::noise <Index> (F, arguments) / h
            + detail::noise <Index> (D, arguments)
          )
    };
}
} // namespace calculisto::thermodynamics::hkf::tests
