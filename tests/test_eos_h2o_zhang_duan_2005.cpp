#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/hkf/eos_h2o_zhang_duan_2005.hpp>
#include <cmath>
#include <limits>
#include <vector>
    using namespace calculisto::thermodynamics::eos::water::zhang_2005;

    struct
table_6_entry_t
{
        double
      temperature        // K
    , pressure           // MPa
    , molar_volume       // cm3/mol
    , delta_molar_volume // cm3/mol
    ;
};

// https://doi.org/10.1016/j.pepi.2004.11.003
    auto const
table_6 = std::vector <table_6_entry_t> // {{{
{
      {523.15, 5000, 12.08, 0.01 }
    , {773.15, 1500, 16.37, 0.04 }
    , {773.15, 2000, 15.38, 0.03 }
    , {773.15, 2500, 14.72, 0.04 }
    , {773.15, 3000, 14.14, 0.03 }
    , {773.15, 3500, 13.71, 0.03 }
    , {773.15, 4000, 13.33, 0.02 }
    , {773.15, 4500, 13.02, 0.02 }
    , {773.15, 5000, 12.73, 0.01 }
    , {773.15, 5500, 12.5, 0.02 }
    , {773.15, 6000, 12.27, 0.02 }
    , {773.15, 6500, 12.07, 0.02 }
    , {773.15, 7000, 11.88, 0.02 }
    , {873.15, 1500, 17.03, 0.07 }
    , {873.15, 2000, 15.91, 0.03 }
    , {873.15, 2500, 15.11, 0.04 }
    , {873.15, 3000, 14.51, 0.01 }
    , {873.15, 3500, 14.04, 0.03 }
    , {873.15, 4000, 13.63, 0.02 }
    , {873.15, 4500, 13.29, 0.03 }
    , {873.15, 5000, 13, 0.01 }
    , {873.15, 5500, 12.73, 0.03 }
    , {873.15, 6000, 12.51, 0.01 }
    , {873.15, 6500, 12.28, 0.02 }
    , {873.15, 7000, 12.1, 0.01 }
    , {873.15, 7500, 11.91, 0.03 }
    , {873.15, 8000, 11.75, 0.01 }
    , {973.15, 1000, 19.68, 0.08 }
    , {973.15, 1500, 17.67, 0.08 }
    , {973.15, 2000, 16.4, 0.04 }
    , {973.15, 2500, 15.55, 0.05 }
    , {973.15, 3000, 14.89, 0.04 }
    , {973.15, 3500, 14.36, 0.04 }
    , {973.15, 4000, 13.94, 0.02 }
    , {973.15, 4500, 13.56, 0.01 }
    , {973.15, 5000, 13.25, 0.03 }
    , {973.15, 5500, 12.97, 0.02 }
    , {973.15, 6000, 12.71, 0.02 }
    , {973.15, 6500, 12.49, 0.02 }
    , {973.15, 7000, 12.29, 0.02 }
    , {973.15, 7500, 12.11, 0.01 }
    , {973.15, 8000, 11.93, 0.01 }
    , {973.15, 8500, 11.78, 0.02 }
    , {1073.15, 2500, 15.98, 0.04 }
    , {1073.15, 3000, 15.28, 0.03 }
    , {1073.15, 3500, 14.7, 0.04 }
    , {1073.15, 4000, 14.24, 0.03 }
    , {1073.15, 4500, 13.83, 0.03 }
    , {1073.15, 5000, 13.49, 0.02 }
    , {1073.15, 5500, 13.2, 0.03 }
    , {1073.15, 6000, 12.93, 0.01 }
    , {1073.15, 6500, 12.7, 0.02 }
    , {1073.15, 7000, 12.48, 0.02 }
    , {1073.15, 7500, 12.27, 0.01 }
    , {1073.15, 8000, 12.11, 0.01 }
    , {1073.15, 8500, 11.95, 0.02 }
    , {1073.15, 9000, 11.78, 0.02 }
    , {1073.15, 9500, 11.65, 0.02 }
    , {1073.15, 10000, 11.52, 0.01 }
    , {1173.15, 1000, 21.65, 0.14 }
    , {1173.15, 1500, 18.97, 0.08 }
    , {1173.15, 2500, 16.41, 0.07 }
    , {1173.15, 4000, 14.53, 0.04 }
    , {1173.15, 4500, 14.12, 0.02 }
    , {1173.15, 5000, 13.74, 0.02 }
    , {1173.15, 5500, 13.43, 0.02 }
    , {1173.15, 6000, 13.15, 0.02 }
    , {1173.15, 6500, 12.89, 0.02 }
    , {1173.15, 7000, 12.66, 0.02 }
    , {1173.15, 7500, 12.47, 0.02 }
    , {1173.15, 8000, 12.28, 0.02 }
    , {1173.15, 8500, 12.1, 0.01 }
    , {1173.15, 9000, 11.95, 0.02 }
    , {1173.15, 9500, 11.8, 0.02 }
    , {1173.15, 10000, 11.66, 0.01 }
    , {1173.15, 11000, 11.41, 0.02 }
    , {1273.15, 1500, 19.7, 0.1 }
    , {1273.15, 2000, 17.97, 0.03 }
    , {1273.15, 2500, 16.89, 0.05 }
    , {1273.15, 3500, 15.34, 0.03 }
    , {1273.15, 4000, 14.82, 0.04 }
    , {1273.15, 4500, 14.37, 0.03 }
    , {1273.15, 5000, 13.98, 0.01 }
    , {1273.15, 5500, 13.67, 0.02 }
    , {1273.15, 6000, 13.36, 0.03 }
    , {1273.15, 6500, 13.1, 0.02 }
    , {1273.15, 7000, 12.87, 0.03 }
    , {1273.15, 7500, 12.64, 0.02 }
    , {1273.15, 8000, 12.46, 0.02 }
    , {1273.15, 8500, 12.27, 0.02 }
    , {1273.15, 9000, 12.11, 0.02 }
    , {1273.15, 9500, 11.95, 0.02 }
    , {1273.15, 10000, 11.8, 0.01 }
    , {1273.15, 11000, 11.54, 0.01 }
    , {1273.15, 12000, 11.31, 0.01 }
    , {1373.15, 1000, 23.71, 0.16 }
    , {1373.15, 1500, 20.43, 0.1 }
    , {1373.15, 2000, 18.56, 0.08 }
    , {1373.15, 4500, 14.64, 0.04 }
    , {1373.15, 5000, 14.23, 0.03 }
    , {1373.15, 5500, 13.87, 0.02 }
    , {1373.15, 6000, 13.57, 0.02 }
    , {1373.15, 6500, 13.29, 0.02 }
    , {1373.15, 7000, 13.05, 0.01 }
    , {1373.15, 7500, 12.82, 0.02 }
    , {1373.15, 8000, 12.62, 0.02 }
    , {1373.15, 8500, 12.42, 0.02 }
    , {1373.15, 9000, 12.26, 0.02 }
    , {1373.15, 9500, 12.1, 0.01 }
    , {1373.15, 10000, 11.95, 0.01 }
    , {1373.15, 11000, 11.68, 0.02 }
    , {1373.15, 12000, 11.45, 0.01 }
    , {1373.15, 13000, 11.21, 0.01 }
    , {1773.15, 100, 153.69, 3.52 }
    , {1773.15, 200, 81.57, 0.72 }
    , {1773.15, 500, 41.08, 0.23 }
    , {1773.15, 1000, 27.85, 0.16 }
    , {1773.15, 2000, 20.65, 0.05 }
    , {1773.15, 5000, 15.18, 0.02 }
    , {1773.15, 10000, 12.49, 0.01 }
    , {1873.15, 1000, 28.83, 0.15 }
    , {1873.15, 1500, 23.85, 0.14 }
    , {1873.15, 2000, 21.2, 0.07 }
    , {1873.15, 3000, 18.22, 0.07 }
    , {1873.15, 3500, 17.29, 0.06 }
    , {1873.15, 4000, 16.53, 0.05 }
    , {1873.15, 4500, 15.94, 0.03 }
    , {1873.15, 5000, 15.42, 0.03 }
    , {1873.15, 5500, 14.97, 0.04 }
    , {1873.15, 6000, 14.58, 0.05 }
    , {1873.15, 6500, 14.24, 0.03 }
    , {1873.15, 7000, 13.96, 0.03 }
    , {1873.15, 7500, 13.67, 0.02 }
    , {1873.15, 8000, 13.43, 0.03 }
    , {1873.15, 8500, 13.19, 0.02 }
    , {1873.15, 9000, 12.99, 0.03 }
    , {1873.15, 9500, 12.79, 0.02 }
    , {1873.15, 10000, 12.62, 0.02 }
    , {1873.15, 11000, 12.31, 0.01 }
    , {1873.15, 12000, 12.02, 0.01 }
    , {1873.15, 13000, 11.77, 0.02 }
    , {1873.15, 14000, 11.54, 0.01 }
    , {1873.15, 15000, 11.34, 0.02 }
    , {1873.15, 16000, 11.15, 0.01 }
    , {1873.15, 17000, 10.99, 0.01 }
    , {1873.15, 18000, 10.82, 0.01 }
    , {1873.15, 19000, 10.69, 0.01 }
    , {2273.15, 100, 200.45, 4.29 }
    , {2273.15, 200, 107.17, 2.25 }
    , {2273.15, 500, 51.05, 0.68 }
    , {2273.15, 1000, 32.9, 0.27 }
    , {2273.15, 2000, 23.28, 0.12 }
    , {2273.15, 5000, 16.32, 0.03 }
    , {2273.15, 10000, 13.13, 0.02 }
    , {2273.15, 20000, 10.85, 0.01 }
    , {2373.15, 1000, 33.95, 0.33 }
    , {2373.15, 1500, 27.36, 0.16 }
    , {2373.15, 2000, 23.72, 0.16 }
    , {2373.15, 2500, 21.5, 0.09 }
    , {2373.15, 3000, 20.02, 0.14 }
    , {2373.15, 3500, 18.84, 0.06 }
    , {2373.15, 4000, 17.91, 0.06 }
    , {2373.15, 4500, 17.18, 0.05 }
    , {2373.15, 5000, 16.52, 0.05 }
    , {2373.15, 5500, 15.98, 0.06 }
    , {2373.15, 6000, 15.57, 0.06 }
    , {2373.15, 6500, 15.16, 0.04 }
    , {2373.15, 7000, 14.77, 0.03 }
    , {2373.15, 7500, 14.47, 0.03 }
    , {2373.15, 8000, 14.19, 0.03 }
    , {2373.15, 8500, 13.9, 0.03 }
    , {2373.15, 9000, 13.68, 0.02 }
    , {2373.15, 9500, 13.46, 0.03 }
    , {2373.15, 10000, 13.26, 0.02 }
    , {2373.15, 11000, 12.9, 0.02 }
    , {2373.15, 12000, 12.57, 0.02 }
    , {2373.15, 13000, 12.29, 0.01 }
    , {2373.15, 14000, 12.03, 0.02 }
    , {2373.15, 15000, 11.81, 0.01 }
    , {2373.15, 16000, 11.6, 0.02 }
    , {2373.15, 17000, 11.41, 0.01 }
    , {2373.15, 18000, 11.22, 0.01 }
    , {2373.15, 19000, 11.07, 0.01 }
    , {2373.15, 20000, 10.92, 0.01 }
    , {2873.15, 1000, 38.68, 0.44 }
    , {2873.15, 1500, 30.46, 0.21 }
    , {2873.15, 2000, 26.22, 0.19 }
    , {2873.15, 2500, 23.6, 0.21 }
    , {2873.15, 3000, 21.69, 0.13 }
    , {2873.15, 3500, 20.3, 0.11 }
    , {2873.15, 4000, 19.19, 0.08 }
    , {2873.15, 4500, 18.35, 0.05 }
    , {2873.15, 5000, 17.66, 0.05 }
    , {2873.15, 5500, 17.02, 0.07 }
    , {2873.15, 6000, 16.46, 0.05 }
    , {2873.15, 6500, 16, 0.04 }
    , {2873.15, 7000, 15.62, 0.04 }
    , {2873.15, 7500, 15.23, 0.05 }
    , {2873.15, 8000, 14.9, 0.05 }
    , {2873.15, 8500, 14.62, 0.04 }
    , {2873.15, 9000, 14.35, 0.04 }
    , {2873.15, 9500, 14.09, 0.04 }
    , {2873.15, 10000, 13.87, 0.03 }
    , {2873.15, 11000, 13.45, 0.03 }
    , {2873.15, 12000, 13.1, 0.02 }
    , {2873.15, 13000, 12.78, 0.03 }
    , {2873.15, 14000, 12.5, 0.01 }
    , {2873.15, 15000, 12.23, 0.01 }
    , {2873.15, 16000, 12.02, 0.01 }
    , {2873.15, 17000, 11.81, 0.01 }
    , {2873.15, 18000, 11.6, 0.03 }
    , {2873.15, 19000, 11.43, 0.02 }
    , {2873.15, 20000, 11.27, 0.01 }
    , {3273.15, 200, 153.27, 2.09 }
    , {3273.15, 500, 70.02, 0.8 }
    , {3273.15, 1000, 42.23, 0.32 }
    , {3273.15, 2000, 28.08, 0.17 }
    , {3273.15, 5000, 18.46, 0.04 }
    , {3273.15, 10000, 14.3, 0.02 }
    , {3273.15, 20000, 11.52, 0.01 }
    , {3373.15, 1000, 43.31, 0.42 }
    , {3373.15, 1500, 33.62, 0.2 }
    , {3373.15, 2000, 28.68, 0.23 }
    , {3373.15, 2500, 25.54, 0.18 }
    , {3373.15, 3000, 23.21, 0.12 }
    , {3373.15, 3500, 21.74, 0.2 }
    , {3373.15, 4000, 20.46, 0.15 }
    , {3373.15, 4500, 19.48, 0.04 }
    , {3373.15, 5000, 18.71, 0.11 }
    , {3373.15, 5500, 17.95, 0.1 }
    , {3373.15, 6000, 17.38, 0.06 }
    , {3373.15, 6500, 16.8, 0.08 }
    , {3373.15, 7000, 16.37, 0.06 }
    , {3373.15, 7500, 15.96, 0.04 }
    , {3373.15, 8000, 15.61, 0.03 }
    , {3373.15, 8500, 15.28, 0.03 }
    , {3373.15, 9000, 14.99, 0.03 }
    , {3373.15, 9500, 14.69, 0.03 }
    , {3373.15, 10000, 14.43, 0.04 }
    , {3373.15, 11000, 13.99, 0.04 }
    , {3373.15, 12000, 13.57, 0.04 }
    , {3373.15, 13000, 13.23, 0.02 }
    , {3373.15, 14000, 12.93, 0.02 }
    , {3373.15, 15000, 12.65, 0.02 }
    , {3373.15, 16000, 12.41, 0.02 }
    , {3373.15, 17000, 12.18, 0.02 }
    , {3373.15, 18000, 11.96, 0.02 }
    , {3373.15, 19000, 11.79, 0.02 }
    , {3373.15, 20000, 11.6, 0.01 }
    , {4273.15, 100, 372.84, 6.59 }
    , {4273.15, 200, 194.09, 2.79 }
    , {4273.15, 500, 86.55, 1.37 }
    , {4273.15, 1000, 51.14, 0.54 }
    , {4273.15, 2000, 32.56, 0.22 }
    , {4273.15, 5000, 20.41, 0.06 }
    , {4273.15, 10000, 15.39, 0.02 }
    , {4273.15, 20000, 12.15, 0.01 }
    , {4273.15, 50000, 9.28, 0.01 }
}; // }}}

// The functions at (D, T) have no precondition: they don't throw. Those at
// (P, T) find a root, and throw where the method doesn't converge.
    namespace
zhang_duan_2005_noexcept_test
{
        namespace
    m = calculisto::thermodynamics::eos::water::zhang_2005;
    static_assert (noexcept (m::pressure_dt (1000., 300.)));
    static_assert (noexcept (
        m::d_pressure_d_density_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_pressure_d_temperature_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_pressure_d_density2_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_pressure_d_temperature2_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_density_d_pressure_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              1000.
            , 300.
        )
    ));
    static_assert (not noexcept (m::density_pt (1e5, 300.)));
    static_assert (not noexcept (m::molar_volume_pt (1e5, 300.)));
} // namespace zhang_duan_2005_noexcept_test

// The functions take floating-point arguments only.
    namespace
zhang_duan_2005_argument_types_test
{
        namespace
    m = calculisto::thermodynamics::eos::water::zhang_2005;
    static_assert (CALCULISTO_HKF_ACCEPTS (double, m::pressure_dt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, m::pressure_dt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, m::pressure_dt (x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, m::pressure_dt (x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, m::pressure_dt (1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_pressure_d_density_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_pressure_d_temperature_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_temperature_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_temperature_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_pressure_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_pressure_d_density2_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_pressure_d_density2_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_pressure_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_pressure_d_temperature2_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_pressure_d_temperature2_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_density_d_pressure_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_pressure_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_pressure_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, m::density_pt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, m::density_pt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, m::density_pt (x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, m::density_pt (x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, m::density_pt (1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, m::molar_volume_pt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, m::molar_volume_pt (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::molar_volume_pt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::molar_volume_pt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::molar_volume_pt (1., x)
    ));
    // The options and the info of Brent's method.
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::density_pt (x, x, m::info::evaluations)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::density_pt (
              x
            , x
            , calculisto::root_finding::brent_options_t <
                  long double
                , long double
              > {}
            , m::info::convergence
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::molar_volume_pt (x, x, m::info::evaluations)
    ));
    // Options of the type of the computation only.
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , m::density_pt (
              x
            , x
            , calculisto::root_finding::brent_options_t <float, float> {}
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , m::molar_volume_pt (
              x
            , x
            , calculisto::root_finding::brent_options_t <
                  long double
                , long double
              > {}
            , m::info::evaluations
          )
    ));
} // namespace zhang_duan_2005_argument_types_test

    namespace
zhang_duan_2005_test
{
        using
    calculisto::thermodynamics::hkf::tests::check_derivative;

    // The functions of density and temperature, of doubles.
        auto const
    pressure_of = [] (double D, double T)
    {
        return pressure_dt (D, T);
    };
        auto const
    d_pressure_d_density = [] (double D, double T)
    {
        return d_pressure_d_density_at_temperature_dt (D, T);
    };
        auto const
    d_pressure_d_temperature = [] (double D, double T)
    {
        return d_pressure_d_temperature_at_density_dt (D, T);
    };
        auto const
    d2_pressure_d_density2 = [] (double D, double T)
    {
        return d2_pressure_d_density2_at_temperature_dt (D, T);
    };
        auto const
    d2_pressure_d_temperature2 = [] (double D, double T)
    {
        return d2_pressure_d_temperature2_at_density_dt (D, T);
    };
        auto const
    d2_pressure_d_density_d_temperature = [] (double D, double T)
    {
        return
            d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
                  D
                , T
            );
    };
        auto const
    d_density_d_temperature = [] (double D, double T)
    {
        return d_density_d_temperature_at_pressure_dt (D, T);
    };
        auto const
    d_density_d_temperature_d_temperature = [] (double D, double T)
    {
        return
            d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                  D
                , T
            );
    };
        auto const
    d_density_d_temperature_d_density = [] (double D, double T)
    {
        return
            d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                  D
                , T
            );
    };

    // The density, and its derivatives there, as functions of pressure and
    // temperature.
        auto const
    density_of = [] (double P, double T)
    {
        return density_pt (P, T);
    };
        auto const
    d_density_d_pressure_pt = [] (double P, double T)
    {
        return d_density_d_pressure_at_temperature_dt (density_pt (P, T), T);
    };
        auto const
    d_density_d_temperature_pt = [] (double P, double T)
    {
        return d_density_d_temperature_at_pressure_dt (density_pt (P, T), T);
    };

    // The range of Table 6, 523 to 4273 K and 0.1 to 50 GPa (densities from 48
    // to 1941 kg/m3), and down to 273.15 K.
        constexpr double
    temperatures[] { 273.15, 573.15, 1073.15, 2273.15, 4273.15 };
        constexpr double
    densities[] { 200., 600., 1000., 1400., 1800. };
    // On the liquid branch: below its maximum at 373.15 K (7.9 GPa).
        constexpr double
    temperatures_pt[] { 373.15, 673.15, 1273.15, 2273.15, 4273.15 };
        constexpr double
    pressures[] { 1e8, 1e9, 5e9 };
} // namespace zhang_duan_2005_test

TEST_CASE("zhang_duan_2005: derivatives of z")
{
        using namespace zhang_duan_2005_test;
        using namespace detail;
    for (auto const temperature: temperatures)
    for (auto const density: densities)
    {
            auto const
        dr = density / 1e3 / critical_density;
            auto const
        tr = critical_temperature / temperature;
        CAPTURE(dr);
        CAPTURE(tr);
        CHECK(check_derivative <1> (
              z_dr_tr <double, double>
            , d_z_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              z_dr_tr <double, double>
            , d_z_d_dr_at_tr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <1> (
              d_z_d_tr_at_dr_dr_tr <double, double>
            , d2_z_d_tr2_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              d_z_d_dr_at_tr_dr_tr <double, double>
            , d2_z_d_dr2_at_tr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <1> (
              d_z_d_dr_at_tr_dr_tr <double, double>
            , d_z_d_dr_at_tr_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
        CHECK(check_derivative <0> (
              d_z_d_tr_at_dr_dr_tr <double, double>
            , d_z_d_dr_at_tr_d_tr_at_dr_dr_tr <double, double>
            , dr
            , tr
        ));
    }
}

TEST_CASE("zhang_duan_2005: derivatives at D and T")
{
        using namespace zhang_duan_2005_test;
    for (auto const temperature: temperatures)
    for (auto const density: densities)
    {
        CAPTURE(temperature);
        CAPTURE(density);
        CHECK(check_derivative <0> (
              pressure_of
            , d_pressure_d_density
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              pressure_of
            , d_pressure_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_pressure_d_density
            , d2_pressure_d_density2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_pressure_d_temperature
            , d2_pressure_d_temperature2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_pressure_d_density
            , d2_pressure_d_density_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_pressure_d_temperature
            , d2_pressure_d_density_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_density_d_temperature
            , d_density_d_temperature_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_density_d_temperature
            , d_density_d_temperature_d_density
            , density
            , temperature
        ));
    }
}

TEST_CASE("zhang_duan_2005: derivatives at P and T")
{
        using namespace zhang_duan_2005_test;
    for (auto const temperature: temperatures_pt)
    for (auto const pressure: pressures)
    {
        CAPTURE(temperature);
        CAPTURE(pressure);
        CHECK(check_derivative <0> (
              density_of
            , d_density_d_pressure_pt
            , pressure
            , temperature
        ));
        CHECK(check_derivative <1> (
              density_of
            , d_density_d_temperature_pt
            , pressure
            , temperature
        ));
    }
}

// The paper compares the model with the molar volumes of Table 6 (from
// molecular dynamics): "an average relative error of 0.27% and maximum error
// of 1.75%". Ours: 0.2716 % and 1.734 %, within half a unit of the last
// digit of the average, and below the maximum.
TEST_CASE("zhang_duan_2005: Table 6")
{
        auto
    sum = 0.;
    for (auto const [temperature, pressure, molar_volume, delta_V]: table_6)
    {
        CAPTURE(temperature);
        CAPTURE(pressure);
            auto const
        [volume, info] = molar_volume_pt (
              pressure * 1e6 // MPa -> Pa
            , temperature
            , info::convergence
        );
        CHECK(info.converged);
        CHECK(not info.function_threw);
        CHECK(not info.no_sign_change);
            auto const
        error = std::abs (volume * 1e6 - molar_volume) / molar_volume;
        CHECK(error <= 1.75e-2);
        sum += error;
    }
        auto const
    average = sum / static_cast <double> (table_6.size ());
    CHECK(std::abs (average - 0.27e-2) <= 0.005e-2);
}

// The density is found on the liquid branch of the isotherm: before, Newton's
// method from 1800 kg/m3 found a root beyond the maximum of the branch at low
// temperatures, where the pressure decreases with the density (e.g. 1784
// kg/m3 at 273.15 K and 100 MPa).
TEST_CASE("zhang_duan_2005 liquid branch")
{
        using
    limits = std::numeric_limits <double>;
    // Densities found by bisection between the minimum of the loop and the
    // maximum of the branch, located by scanning the isotherm (sandbox).
        struct
    reference_t
    {
            double
          temperature
        , pressure
        , density
        ;
    };
    for (auto const [temperature, pressure, expected]: {
          reference_t { 273.15, 1e8, 1041.7922873561006 }
        , reference_t { 273.15, 2e9, 1420.3777950343635 }
        , reference_t { 323.15, 1e9, 1221.7519160108172 }
        , reference_t { 323.15, 4e9, 1572.9267852355933 }
        , reference_t { 373.15, 7.9e9, 1855.2799869726944 }
    }){
            auto const
        density = density_pt (pressure, temperature);
            auto const
        slope = 1 / d_density_d_pressure_at_temperature_dt (
              density
            , temperature
        );
        // Within the noise of the pressure (measured: 5 epsilons of
        // density + pressure / slope at most in the range of the model).
        CHECK(
               std::fabs (density - expected)
            <= 16 * limits::epsilon () * (density + pressure / slope)
        );
        CHECK(
               molar_volume_pt (pressure, temperature)
            == molar_mass * 1e-3 / density
        );
    }
    // In the range of the model, either the density is a root where the
    // pressure rises with the density, or the branch doesn't reach the
    // pressure (measured: 5 epsilons at most, on 39,266 states).
    for (auto temperature = 273.15; temperature <= 2000.; temperature += 25.)
    {
        for (auto exponent = 8.; exponent <= 10.3; exponent += 0.1)
        {
                auto const
            pressure = std::pow (10., exponent);
            try
            {
                    auto const
                density = density_pt (pressure, temperature);
                    auto const
                slope = 1 / d_density_d_pressure_at_temperature_dt (
                      density
                    , temperature
                );
                CHECK(slope > 0);
                CHECK(
                       std::fabs (pressure_dt (density, temperature) - pressure)
                    <= 16 * limits::epsilon () * (density * slope + pressure)
                );
            }
            catch (no_liquid_root_e const&)
            {
                // Above the maximum of the branch, at low temperatures.
                CHECK(temperature < 500.);
            }
        }
    }
    // Above the maximum of the branch at 273.15 K (2.5 GPa), and below the
    // minimum of the loop at 650 K, where only a vapour exists.
    CHECK_THROWS_AS(density_pt (3.2e9, 273.15), no_liquid_root_e);
    CHECK_THROWS_AS(density_pt (2e10, 273.15), no_liquid_root_e);
    CHECK_THROWS_AS(density_pt (1e6, 650.), no_liquid_root_e);
    CHECK_THROWS_AS(molar_volume_pt (3.2e9, 273.15), no_liquid_root_e);
    // The info counts the evaluations of the bracketing too: those of
    // Brent's method on the bracket, plus those that found it.
        auto const
    [density, info] = density_pt (1e8, 273.15, info::evaluations);
        auto const
    bracket = detail::liquid_bracket_pt (1e8, 273.15);
        auto const
    [same_density, brent_info] = calculisto::root_finding::brent (
          [] (double d) { return pressure_dt (d, 273.15) - 1e8; }
        , bracket.low
        , bracket.high
        , {}
        , info::evaluations
    );
    CHECK(same_density == density);
    CHECK(
           info.evaluation_count
        == brent_info.evaluation_count + bracket.evaluation_count
    );
}
// vim: foldmethod=marker
