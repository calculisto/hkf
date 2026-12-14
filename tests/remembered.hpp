#pragma once
#include <map>
#include <type_traits>
#include <utility>

    namespace
calculisto::thermodynamics::hkf::tests
{
// A function of two numbers that computes its value at each point once: the
// derivative checks evaluate the properties of water at the same points many
// times (the function and its derivative on the same grid, several checks
// along the same argument), and computing them, the density found by a root
// finder, takes most of their time. The values are those of the function:
// it is deterministic.
    template <class Function>
    struct
remembered_t
{
        using
    value_type = std::remove_cvref_t <
        std::invoke_result_t <Function const&, double, double>
    >;

        Function
    function;
        mutable std::map <std::pair <double, double>, value_type>
    values {};

        value_type const&
    operator () (double a, double b) const
    {
            auto const
        point = std::pair { a, b };
            auto
        it = values.find (point);
        if (it == values.end ())
        {
            it = values.emplace (point, function (a, b)).first;
        }
        return it->second;
    }
};
    template <class Function>
remembered_t (Function) -> remembered_t <Function>;
} // namespace calculisto::thermodynamics::hkf::tests
