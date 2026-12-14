#include <doctest/doctest.h>
#include "remembered.hpp"
#include "test_tools.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/hkf/eos_h2o_iapws_95.hpp>
#include <calculisto/h2o/johnson_norton_1991.hpp>
#include <calculisto/h2o/sverjensky_2014.hpp>
#include <calculisto/h2o/uematsu_franck_1980.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
    using namespace calculisto::thermodynamics::hkf;
    using namespace calculisto::thermodynamics::hkf::eos_h2o;
    namespace
iapws = calculisto::thermodynamics::h2o::iapws;

    namespace
iapws_95_test
{
        using
    calculisto::finite_difference::check_derivative;
        using
    calculisto::thermodynamics::hkf::tests::remembered_t;

        auto const
    iapws_95 = iapws_95_t <double> {};

    // The properties of water at (P, T), computed once: the derivative
    // checks of the heat capacity and of the entropy evaluate them at the
    // same points.
        auto const
    iapws_95_tp = remembered_t { [] (double P, double T)
    {
        return iapws_95.compute_properties_tp (T, P);
    } };

    // Checks that two sets of water properties are the same.
        void
    check_same (
          properties_h2o_t <double> const& a
        , properties_h2o_t <double> const& b
    ){
            auto const&
        a_m = a.molal_properties;
            auto const&
        b_m = b.molal_properties;
        CHECK(a_m.volume == b_m.volume);
        CHECK(a_m.isobaric_heat_capacity == b_m.isobaric_heat_capacity);
        CHECK(a_m.entropy == b_m.entropy);
        CHECK(a_m.enthalpy == b_m.enthalpy);
        CHECK(a_m.gibbs_energy == b_m.gibbs_energy);
        CHECK(a.density == b.density);
        CHECK(a.born_q == b.born_q);
        CHECK(a.born_z == b.born_z);
        CHECK(a.born_y == b.born_y);
        CHECK(a.born_x == b.born_x);
        CHECK(
               a.d_density_d_pressure_at_temperature
            == b.d_density_d_pressure_at_temperature
        );
        CHECK(a.hkf_g == b.hkf_g);
        CHECK(
               a.d_hkf_g_d_pressure_at_temperature
            == b.d_hkf_g_d_pressure_at_temperature
        );
        CHECK(
               a.d_hkf_g_d_temperature_at_pressure
            == b.d_hkf_g_d_temperature_at_pressure
        );
        CHECK(
               a.d2_hkf_g_d_temperature2_at_pressure
            == b.d2_hkf_g_d_temperature2_at_pressure
        );
    }

    // Whether the state is liquid or supercritical (compute_properties_tp
    // gives the vapor below the saturation pressure).
        bool
    liquid_or_supercritical (double T, double P)
    {
        return
               T >= iapws::critical_temperature
            or P >= std::get <0> (iapws::r6_inverse::saturation_pressure_t (T))
        ;
    }
} // namespace iapws_95_test

// In the stable domain, the density-based entry point reproduces the
// pressure-based one: the density at (T, P) gives back the same properties.
// The properties at (D, T) have no precondition: they don't throw. Those at
// (P, T), and the constructor, which computes them at T_r, P_r, find the
// density, and throw where the method doesn't converge.
    namespace
iapws_95_noexcept_test
{
        using
    eos_t = calculisto::thermodynamics::hkf::eos_h2o::iapws_95_t <double>;
    static_assert (noexcept (
        std::declval <eos_t const&> ().compute_properties_dt (1000., 300.)
    ));
    static_assert (noexcept (
        std::declval <eos_t const&> ().dielectric_model ()
    ));
    static_assert (not noexcept (
        std::declval <eos_t const&> ().compute_properties_tp (300., 1e5)
    ));
    static_assert (not std::is_nothrow_default_constructible_v <eos_t>);
} // namespace iapws_95_noexcept_test

// The equation of state takes floating-point numbers only.
    template <class T>
    concept
iapws_95_accepts = requires
{
    typename calculisto::thermodynamics::hkf::eos_h2o::iapws_95_t <T>;
};
static_assert (iapws_95_accepts <double>);
static_assert (iapws_95_accepts <float>);
static_assert (iapws_95_accepts <long double>);
static_assert (not iapws_95_accepts <int>);

// A float equation of state computes in double, as the coefficients are
// doubles, and stores the results in float: at a temperature and a pressure
// that are floats, they are those of the double one, rounded.
TEST_CASE("iapws_95_t <float> rounds the results of iapws_95_t <double>")
{
        auto const
    eos_f = iapws_95_t <float> {};
        auto const
    eos_d = iapws_95_t <double> {};
        auto const
    rounded = [] (double x) { return static_cast <float> (x); };
    for (auto const& [temperature, pressure]: {
          std::pair { 300.f, 1e5f }
        , std::pair { 400.f, 1e7f }
        , std::pair { 600.f, 5e7f }
        , std::pair { 800.f, 2e8f }
    })
    {
            auto const
        T = opaque <float> (temperature);
            auto const
        P = opaque <float> (pressure);
        CAPTURE(T);
        CAPTURE(P);
            auto const
        f = eos_f.compute_properties_tp (T, P);
            auto const
        d = eos_d.compute_properties_tp (double { T }, double { P });
        CHECK(
            f.molal_properties.volume
            == rounded (d.molal_properties.volume)
        );
        CHECK(
            f.molal_properties.isobaric_heat_capacity
            == rounded (d.molal_properties.isobaric_heat_capacity)
        );
        CHECK(
            f.molal_properties.entropy
            == rounded (d.molal_properties.entropy)
        );
        CHECK(
            f.molal_properties.enthalpy
            == rounded (d.molal_properties.enthalpy)
        );
        CHECK(
            f.molal_properties.gibbs_energy
            == rounded (d.molal_properties.gibbs_energy)
        );
        CHECK(f.density == rounded (d.density));
        CHECK(f.born_q == rounded (d.born_q));
        CHECK(f.born_z == rounded (d.born_z));
        CHECK(f.born_y == rounded (d.born_y));
        CHECK(f.born_x == rounded (d.born_x));
        CHECK(
            f.d_density_d_pressure_at_temperature
            == rounded (d.d_density_d_pressure_at_temperature)
        );
        CHECK(f.hkf_g == rounded (d.hkf_g));
        CHECK(
            f.d_hkf_g_d_pressure_at_temperature
            == rounded (d.d_hkf_g_d_pressure_at_temperature)
        );
        CHECK(
            f.d_hkf_g_d_temperature_at_pressure
            == rounded (d.d_hkf_g_d_temperature_at_pressure)
        );
        CHECK(
            f.d2_hkf_g_d_temperature2_at_pressure
            == rounded (d.d2_hkf_g_d_temperature2_at_pressure)
        );
        CHECK(f.born_z_ref == rounded (d.born_z_ref));
        CHECK(f.born_y_ref == rounded (d.born_y_ref));
    }
}

// compute_properties_tp computes the properties at the density it finds:
// those of compute_properties_dt at that density.
TEST_CASE("compute_properties_dt agrees with compute_properties_tp")
{
        using namespace iapws_95_test;
        using
    limits = std::numeric_limits <double>;
    for (auto const temperature: {
          273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15
    })
    for (auto const pressure: { 1e5, 1e7, 5e7, 1e8, 5e8 })
    {
            auto const
        T = opaque <double> (temperature);
            auto const
        P = opaque <double> (pressure);
        if (not liquid_or_supercritical (T, P))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            auto const
        D = iapws::r6_inverse::density_pt (P, T);
        check_same (
              iapws_95.compute_properties_tp (T, P)
            , iapws_95.compute_properties_dt (D, T)
        );
        // The pressure at that density is the one given, within the noise of
        // the root (measured: 104 epsilons of P + D dP/dD at most, on 16,000
        // states from 273.16 to 1273.15 K and 0.1 to 1000 MPa).
            auto const
        slope = iapws::r6::d_pressure_d_density_at_temperature_dt (D, T);
        CHECK(within_relative (
              iapws::r6::pressure_dt (D, T)
            , P
            , 0.
            , 256 * limits::epsilon () * (P + D * slope)
        ));
    }
}

// Metastable liquid below the saturation pressure, which compute_properties_tp
// cannot reach (it returns the vapor): the density is that of the liquid
// branch, and the Gibbs energy is consistent with the volume,
// (dG/dP)_T = V.
TEST_CASE("compute_properties_dt gives metastable liquid")
{
        using namespace iapws_95_test;
    for (auto const T: { 323.15, 373.15, 423.15, 473.15, 523.15 }) // K
    for (auto const f: { 0.9, 0.5 })                               // P / p_sat
    {
        CAPTURE(T);
        CAPTURE(f);
            auto const
        [p_sat, D_l, D_v] = iapws::r6_inverse::saturation_pressure_t (T);
            auto const
        P = f * p_sat;
            auto const
        density = [&] (double P_, double)
        {
            return iapws::r6_inverse::density_pt (P_, T, D_l);
        };
            auto const
        D = density (P, T);
        REQUIRE(D < D_l);
        REQUIRE(D > 0.95 * D_l);
        REQUIRE(iapws::r6::d_pressure_d_density_at_temperature_dt (D, T) > 0);

        // compute_properties_tp gives the vapor there.
        CHECK(iapws_95.compute_properties_tp (T, P).density < D_v * 1.0001);

            auto const
        metastable = iapws_95.compute_properties_dt (D, T);
        CHECK(metastable.density == D);
        CHECK(std::isfinite (metastable.born_q));
        CHECK(std::isfinite (metastable.born_x));
        CHECK(std::isfinite (metastable.hkf_g));

            auto const
        molal = [&] (double P_, double T_)
        {
            return iapws_95.compute_properties_dt (density (P_, T_), T_)
                .molal_properties;
        };
        CHECK(check_derivative <0> (
              [&] (double P_, double T_) { return molal (P_, T_).gibbs_energy; }
            , [&] (double P_, double T_) { return molal (P_, T_).volume; }
            , P
            , T
        ));
    }
}

// The default dielectric model is IAPWS R8-97.
TEST_CASE("iapws_95_t uses IAPWS R8-97 by default")
{
        using namespace iapws_95_test;
    CHECK(iapws_95.dielectric_model () == dielectric_model_t::iapws_r8_97);
        auto const
    r8 = iapws_95_t <double> { dielectric_model_t::iapws_r8_97 };
    for (auto const temperature: { 298.15, 473.15, 673.15 }) // K
    for (auto const pressure: { 5e7, 1e8 })                  // Pa
    {
            auto const
        T = opaque <double> (temperature);
            auto const
        P = opaque <double> (pressure);
        CAPTURE(T);
        CAPTURE(P);
        check_same (
              iapws_95.compute_properties_tp (T, P)
            , r8.compute_properties_tp (T, P)
        );
    }
}

// With another dielectric model, Z = -1/epsilon of that model, at the
// IAPWS-95 density; the properties that do not depend on the dielectric
// constant are unchanged.
TEST_CASE("iapws_95_t with the other dielectric models")
{
        using namespace iapws_95_test;
        namespace
    h2o = calculisto::thermodynamics::h2o;
    for (auto const model: {
          dielectric_model_t::sverjensky_2014
        , dielectric_model_t::johnson_norton_1991
        , dielectric_model_t::uematsu_franck_1980
    })
    for (auto const temperature: { 373.15, 473.15, 673.15 }) // K
    for (auto const pressure: { 1e8, 3e8 })                  // Pa
    {
            auto const
        T = opaque <double> (temperature);
            auto const
        P = opaque <double> (pressure);
        CAPTURE(static_cast <int> (model));
        CAPTURE(T);
        CAPTURE(P);
            auto const
        eos = iapws_95_t <double> { model };
        CHECK(eos.dielectric_model () == model);
            auto const
        r = eos.compute_properties_tp (T, P);
            auto const
        r8 = iapws_95.compute_properties_tp (T, P);
            auto const
        D = iapws::r6_inverse::density_pt (P, T);
            auto const
        E = model == dielectric_model_t::sverjensky_2014
            ? h2o::sverjensky_2014::relative_permittivity_dt (D, T)
            : model == dielectric_model_t::johnson_norton_1991
            ? h2o::johnson_norton_1991::relative_permittivity_dt (D, T)
            : h2o::uematsu_franck_1980::relative_permittivity_dt (D, T);
        CHECK(r.born_z == -1 / E);
        CHECK(r.born_z != r8.born_z);
        CHECK(r.density == r8.density);
        CHECK(
               r.molal_properties.gibbs_energy
            == r8.molal_properties.gibbs_energy
        );
        CHECK(r.molal_properties.volume == r8.molal_properties.volume);
        CHECK(r.hkf_g == r8.hkf_g);
    }
}

// Q = (dZ/dP)_T, Y = (dZ/dT)_P and X = (dY/dT)_P, for each dielectric model
// (as in test_born.cpp, here through iapws_95_t).
TEST_CASE("iapws_95_t: Born functions are derivatives of Z")
{
        using namespace iapws_95_test;
    for (auto const model: {
          dielectric_model_t::iapws_r8_97
        , dielectric_model_t::sverjensky_2014
        , dielectric_model_t::johnson_norton_1991
        , dielectric_model_t::uematsu_franck_1980
    })
    for (auto const T: { 373.15, 473.15, 573.15, 673.15 }) // K
    for (auto const P: { 5e7, 1e8, 3e8 })                 // Pa
    {
        CAPTURE(static_cast <int> (model));
        CAPTURE(T);
        CAPTURE(P);
            auto const
        eos = iapws_95_t <double> { model };
        // The four functions are evaluated at the same points.
            auto const
        at = remembered_t {
            [&] (double P_, double T_)
            {
                return eos.compute_properties_tp (T_, P_);
            }
        };
            auto const
        Z = [&] (double P_, double T_) { return at (P_, T_).born_z; };
            auto const
        Q = [&] (double P_, double T_) { return at (P_, T_).born_q; };
            auto const
        Y = [&] (double P_, double T_) { return at (P_, T_).born_y; };
            auto const
        X = [&] (double P_, double T_) { return at (P_, T_).born_x; };
        CHECK(check_derivative <0> (Z, Q, P, T));
        CHECK(check_derivative <1> (Z, Y, P, T));
        CHECK(check_derivative <1> (Y, X, P, T));
    }
}

// The isobaric heat capacity of water is (dH/dT)_P and T (dS/dT)_P: a check
// of R6's heat capacity independent of its formula, in the liquid and
// supercritical states.
TEST_CASE("iapws_95_t: heat capacity of water from its enthalpy and entropy")
{
        using namespace iapws_95_test;
    for (auto const T: {
          273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15, 1073.15
        , 1273.15
    }) // K
    for (auto const P: { 1e5, 1e7, 5e7, 1e8, 5e8, 1e9 }) // Pa
    {
        if (not liquid_or_supercritical (T, P))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            auto const
        molal = [&] (double P_, double T_)
        {
            return iapws_95_tp (P_, T_).molal_properties;
        };
            auto const
        H = [&] (double P_, double T_) { return molal (P_, T_).enthalpy; };
            auto const
        S = [&] (double P_, double T_) { return molal (P_, T_).entropy; };
            auto const
        Cp = [&] (double P_, double T_)
        {
            return molal (P_, T_).isobaric_heat_capacity;
        };
            auto const
        Cp_over_T = [&] (double P_, double T_) { return Cp (P_, T_) / T_; };
        CHECK(check_derivative <1> (H, Cp, P, T));
        CHECK(check_derivative <1> (S, Cp_over_T, P, T));
    }
}

// The entropy of water is -(dG/dT)_P: the entropy and the Gibbs energy
// translate the entropy of IAPWS-95 by the same offset.
TEST_CASE("iapws_95_t: entropy of water from its Gibbs energy")
{
        using namespace iapws_95_test;
    for (auto const T: {
          273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15, 1073.15
        , 1273.15
    }) // K
    for (auto const P: { 1e5, 1e7, 5e7, 1e8, 5e8, 1e9 }) // Pa
    {
        if (not liquid_or_supercritical (T, P))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            auto const
        molal = [&] (double P_, double T_)
        {
            return iapws_95_tp (P_, T_).molal_properties;
        };
            auto const
        G = [&] (double P_, double T_) { return molal (P_, T_).gibbs_energy; };
            auto const
        minus_S = [&] (double P_, double T_)
        {
            return -molal (P_, T_).entropy;
        };
        CHECK(check_derivative <1> (G, minus_S, P, T));
    }
}
