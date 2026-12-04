#include <doctest/doctest.h>
    using doctest::Approx;
#include "test_tools.hpp"
#include <calculisto/hkf/dielectric_constant_uematsu_franck_1980.hpp>
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using calculisto::finite_difference::central_finite_difference;


    using namespace calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980;

// The functions have no precondition: they don't throw.
    namespace
uematsu_franck_1980_noexcept_test
{
        namespace
    m = calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980;
    static_assert (noexcept (m::dielectric_constant_dt (1000., 300.)));
    static_assert (noexcept (
        m::d_dielectric_constant_d_density_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_temperature_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_density2_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_temperature2_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_pressure_at_temperature_dt (
              1000.
            , 300.
            , 5e-7
        )
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_temperature_at_pressure_dt (
              1000.
            , 300.
            , -0.3
        )
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1000.
            , 300.
            , -0.3
            , -1e-2
            , -1e-3
        )
    ));
} // namespace uematsu_franck_1980_noexcept_test

// The functions take floating-point arguments only.
    namespace
uematsu_franck_1980_argument_types_test
{
        namespace
    m = calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980;
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::dielectric_constant_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::dielectric_constant_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (1., 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (1., 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , 1.
            , 1.
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , x
            , 1.
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , x
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , 1.
            , x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , 1.
            , 1.
            , x
          )
    ));
} // namespace uematsu_franck_1980_argument_types_test

TEST_CASE("dielectric_constant_uematsu_franck_1980")
{
        const auto
    density = 999.;
        const auto
    temperature = 25 + 273.15;
        const auto
    reduced_temperature = temperature / reference_temperature;
    SUBCASE("detail")
    {
            using namespace calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980::detail;
        CHECK(d_k_1_d_reduced_temperature (reduced_temperature) == Approx { 
            central_finite_difference (
                  k_1 <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d_k_2_d_reduced_temperature (reduced_temperature) == Approx { 
            central_finite_difference (
                  k_2 <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d_k_3_d_reduced_temperature (reduced_temperature) == Approx { 
            central_finite_difference (
                  k_3 <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d_k_4_d_reduced_temperature (reduced_temperature) == Approx { 
            central_finite_difference (
                  k_4 <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
            using namespace calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980::detail;
        CHECK(d2_k_1_d_reduced_temperature2 (reduced_temperature) == Approx { 
            central_finite_difference (
                  d_k_1_d_reduced_temperature <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d2_k_2_d_reduced_temperature2 (reduced_temperature) == Approx { 
            central_finite_difference (
                  d_k_2_d_reduced_temperature <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d2_k_3_d_reduced_temperature2 (reduced_temperature) == Approx { 
            central_finite_difference (
                  d_k_3_d_reduced_temperature <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
        CHECK(d2_k_4_d_reduced_temperature2 (reduced_temperature) == Approx { 
            central_finite_difference (
                  d_k_4_d_reduced_temperature <double>
                , 1e-6
                , reduced_temperature
            ) 
        });
    }
    CHECK(
        d_dielectric_constant_d_density_at_temperature_dt (
              density
            , temperature
        )
        ==
        Approx { central_finite_difference <0> (
            dielectric_constant_dt <double, double>
            , 1e-6
            , density
            , temperature
        ) }
    );
    CHECK(
        d2_dielectric_constant_d_density2_at_temperature_dt (
              density
            , temperature
        )
        ==
        Approx { central_finite_difference <0> (
            d_dielectric_constant_d_density_at_temperature_dt <double, double>
            , 1e-6
            , density
            , temperature
        ) }
    );
    CHECK(
        d_dielectric_constant_d_temperature_at_density_dt (
              density
            , temperature
        )
        ==
        Approx { central_finite_difference <1> (
            dielectric_constant_dt <double, double>
            , 1e-6
            , density
            , temperature
        ) }
    );
    CHECK(
        d2_dielectric_constant_d_temperature2_at_density_dt (
              density
            , temperature
        )
        ==
        Approx { central_finite_difference <1> (
            d_dielectric_constant_d_temperature_at_density_dt <double, double>
            , 1e-6
            , density
            , temperature
        ) }
    );
}

// The table of the release (Uematsu and Franck, 1980, Appendix C), computed
// with the densities of IFC-68; here with those of IAPWS-95, hence a
// tolerance of 0.3 %. Points up to 100 MPa only: above, the table used Juza's
// equation of state, whose densities differ more from IAPWS-95's (1.1 % on
// epsilon at 773.15 K, 500 MPa).
TEST_CASE("dielectric_constant_uematsu_franck_1980: table of the release")
{
    struct point { double T, P, epsilon; }; // K, MPa
    for (const auto [T, P, epsilon]: {
          point { 273.15,  10., 88.28 }
        , point { 298.15,  10., 78.85 }
        , point { 298.15, 100., 82.08 }
        , point { 373.15,  50., 57.08 }
        , point { 473.15, 100., 38.17 }
        , point { 573.15, 100., 25.17 }
        , point { 673.15, 100., 16.05 }
        , point { 773.15, 100.,  9.29 }
        , point { 823.15, 100.,  6.88 }
        , point { 823.15,  10.,  1.10 }
    })
    {
        CAPTURE(T);
        CAPTURE(P);
            const auto
        D = calculisto::thermodynamics::iapws::r6_inverse::density_pt (P * 1e6, T);
        CHECK(dielectric_constant_dt (D, T) == Approx { epsilon }.epsilon (3e-3));
    }
}
// vim: foldmethod=marker
