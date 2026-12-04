#pragma once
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
