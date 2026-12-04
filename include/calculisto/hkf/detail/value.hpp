#pragma once
#include <concepts>
#include <type_traits>

    namespace
calculisto::thermodynamics::hkf::detail
{
// The type in which the functions compute: that of their arguments, at least
// double, the type of the coefficients (as decltype (a * b * 1.)).
    template <class... T>
        requires (std::floating_point <std::remove_cvref_t <T>> and ...)
    using
value_t = std::common_type_t <T..., double>;
} // namespace calculisto::thermodynamics::hkf::detail
