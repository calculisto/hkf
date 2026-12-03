#include <doctest/doctest.h>
    using doctest::Approx;
#include <calculisto/hkf/eos_h2o_iapws.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;
#include <cmath>
#include <type_traits>
#include <utility>
    using namespace calculisto::thermodynamics::hkf;
    using namespace calculisto::thermodynamics;

    const auto
iapws_eos = iapws_eos_t <double> {};

namespace
{
    // Compares two sets of water properties, relative to the larger magnitude
    // (absolute below 1e-30, for the terms that vanish, e.g. the g-function at
    // high density).
        void
    check_same (
          properties_h2o_t <double> const& a
        , properties_h2o_t <double> const& b
        , double epsilon
    ){
            const auto
        same = [epsilon](double x, double y)
        {
                const auto
            scale = std::max (std::fabs (x), std::fabs (y));
            return scale < 1e-30 || std::fabs (x - y) <= epsilon * scale;
        };
        CHECK(same (a.molal_properties.volume, b.molal_properties.volume));
        CHECK(same (a.molal_properties.isobaric_heat_capacity, b.molal_properties.isobaric_heat_capacity));
        CHECK(same (a.molal_properties.entropy, b.molal_properties.entropy));
        CHECK(same (a.molal_properties.enthalpy, b.molal_properties.enthalpy));
        CHECK(same (a.molal_properties.gibbs_energy, b.molal_properties.gibbs_energy));
        CHECK(same (a.density, b.density));
        CHECK(same (a.born_q, b.born_q));
        CHECK(same (a.born_z, b.born_z));
        CHECK(same (a.born_y, b.born_y));
        CHECK(same (a.born_x, b.born_x));
        CHECK(same (a.d_density_d_pressure_at_temperature, b.d_density_d_pressure_at_temperature));
        CHECK(same (a.hkf_g, b.hkf_g));
        CHECK(same (a.d_hkf_g_d_pressure_at_temperature, b.d_hkf_g_d_pressure_at_temperature));
        CHECK(same (a.d_hkf_g_d_temperature_at_pressure, b.d_hkf_g_d_temperature_at_pressure));
        CHECK(same (a.d2_hkf_g_d_temperature2_at_pressure, b.d2_hkf_g_d_temperature2_at_pressure));
    }
} // namespace

// In the stable domain, the density-based entry point reproduces the
// pressure-based one: the density at (T, P) gives back the same properties.
// The properties at (D, T) have no precondition: they don't throw. Those at
// (P, T), and the constructor, which computes them at T_ref, P_ref, find the
// density, and throw where the method doesn't converge.
    namespace
iapws_eos_noexcept_test
{
        using
    eos_t = calculisto::thermodynamics::hkf::iapws_eos_t <double>;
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
} // namespace iapws_eos_noexcept_test

TEST_CASE("compute_properties_dt agrees with compute_properties_tp in the stable domain")
{
    for (const auto T: { 273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15 }) // K
    for (const auto P: { 1e5, 1e7, 5e7, 1e8, 5e8 })                                 // Pa
    {
        // Below the saturation pressure, compute_properties_tp returns the vapor:
        // only the liquid and supercritical states are compared here.
        if (T < iapws::critical_temperature
            && P < std::get <0> (iapws::r6_inverse::saturation_pressure_t (T)))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            const auto
        D = iapws::r6_inverse::density_pt (P, T);
        check_same (
              iapws_eos.compute_properties_tp (T, P)
            , iapws_eos.compute_properties_dt (D, T)
            , 1e-12
        );
        // The pressure computed from the density is the one given.
        CHECK(iapws::r6::pressure_dt (D, T) == Approx { P }.epsilon (1e-8));
    }
}

// Metastable liquid below the saturation pressure, which compute_properties_tp
// cannot reach (it returns the vapor). The properties must continue those of
// the saturated liquid: the density changes little, and the Gibbs energy
// follows (dG/dP)_T = V.
TEST_CASE("compute_properties_dt gives metastable liquid below the saturation pressure")
{
    for (const auto T: { 323.15, 373.15, 423.15, 473.15, 523.15 }) // K
    for (const auto f: { 0.9, 0.5 })                               // P / p_sat
    {
        CAPTURE(T);
        CAPTURE(f);
            const auto
        [p_sat, D_l, D_v] = iapws::r6_inverse::saturation_pressure_t (T);
            const auto
        P = f * p_sat;
            const auto
        D = iapws::r6_inverse::density_pt (P, T, D_l);
        REQUIRE(D < D_l);
        REQUIRE(D > 0.95 * D_l);
        REQUIRE(iapws::r6::d_pressure_d_density_at_temperature_dt (D, T) > 0);

            const auto
        metastable = iapws_eos.compute_properties_dt (D, T);
            const auto
        saturated = iapws_eos.compute_properties_dt (D_l, T);

        // compute_properties_tp gives the vapor there.
        CHECK(iapws_eos.compute_properties_tp (T, P).density < D_v * 1.0001);

        CHECK(metastable.density == Approx { D });
        CHECK(std::isfinite (metastable.born_q));
        CHECK(std::isfinite (metastable.born_x));
        CHECK(std::isfinite (metastable.hkf_g));

        // G(P) - G(p_sat) = ∫ V dP, with V nearly constant (trapezoidal rule).
            const auto
        dG = metastable.molal_properties.gibbs_energy
            - saturated.molal_properties.gibbs_energy;
            const auto
        V_mean = (metastable.molal_properties.volume
            + saturated.molal_properties.volume) / 2;
        CHECK(dG == Approx { V_mean * (P - p_sat) }.epsilon (1e-4));
    }
}

// The default dielectric model is IAPWS R8-97.
TEST_CASE("iapws_eos_t uses IAPWS R8-97 by default")
{
    CHECK(iapws_eos.dielectric_model () == dielectric_model_t::iapws_r8_97);
        const auto
    r8 = iapws_eos_t <double> { dielectric_model_t::iapws_r8_97 };
    for (const auto T: { 298.15, 473.15, 673.15 }) // K
    for (const auto P: { 5e7, 1e8 })              // Pa
    {
        CAPTURE(T);
        CAPTURE(P);
        check_same (
              iapws_eos.compute_properties_tp (T, P)
            , r8.compute_properties_tp (T, P)
            , 0.
        );
    }
}

// With another dielectric model, Z = -1/epsilon of that model, at the IAPWS-95
// density; the properties that do not depend on the dielectric constant are
// unchanged.
TEST_CASE("iapws_eos_t with Sverjensky et al. (2014), Johnson and Norton (1991), Uematsu and Franck (1980)")
{
        namespace
    dc = calculisto::thermodynamics::hkf::dielectric_constant;
    for (const auto model: { dielectric_model_t::sverjensky_2014, dielectric_model_t::johnson_norton_1991, dielectric_model_t::uematsu_franck_1980 })
    for (const auto T: { 373.15, 473.15, 673.15 }) // K
    for (const auto P: { 1e8, 3e8 })              // Pa
    {
        CAPTURE(static_cast <int> (model));
        CAPTURE(T);
        CAPTURE(P);
            const auto
        eos = iapws_eos_t <double> { model };
        CHECK(eos.dielectric_model () == model);
            const auto
        r = eos.compute_properties_tp (T, P);
            const auto
        r8 = iapws_eos.compute_properties_tp (T, P);
            const auto
        D = iapws::r6_inverse::density_pt (P, T);
            const auto
        E = model == dielectric_model_t::sverjensky_2014
            ? dc::sverjensky_2014::dielectric_constant_dt (D, T)
            : model == dielectric_model_t::johnson_norton_1991
            ? dc::johnson_norton_1991::dielectric_constant_dt (D, T)
            : dc::uematsu_franck_1980::dielectric_constant_dt (D, T);
        CHECK(r.born_z == Approx { -1 / E }.epsilon (1e-12));
        // The models differ (by less than 10 % on epsilon here).
        CHECK(r.born_z != r8.born_z);
        CHECK(r.born_z == Approx { r8.born_z }.epsilon (0.1));
        CHECK(r.density == r8.density);
        CHECK(r.molal_properties.gibbs_energy == r8.molal_properties.gibbs_energy);
        CHECK(r.molal_properties.volume == r8.molal_properties.volume);
        CHECK(r.hkf_g == r8.hkf_g);
    }
}

// Q = (dZ/dP)_T, Y = (dZ/dT)_P and X = (dY/dT)_P, by finite differences, for
// each dielectric model (as in test_born.cpp, here through iapws_eos_t).
TEST_CASE("iapws_eos_t: Born functions consistent with finite differences, for each dielectric model")
{
    for (const auto model: {
          dielectric_model_t::iapws_r8_97
        , dielectric_model_t::sverjensky_2014
        , dielectric_model_t::johnson_norton_1991
        , dielectric_model_t::uematsu_franck_1980
    })
    for (const auto T: { 373.15, 473.15, 573.15, 673.15 }) // K
    for (const auto P: { 5e7, 1e8, 3e8 })                 // Pa
    {
        CAPTURE(static_cast <int> (model));
        CAPTURE(T);
        CAPTURE(P);
            const auto
        eos = iapws_eos_t <double> { model };
            const auto
        at = [&](double P_, double T_) { return eos.compute_properties_tp (T_, P_); };
            const auto
        r = at (P, T);
            const auto
        q_fd = central_finite_difference ([&](double P_) { return at (P_, T).born_z; }, P * 1e-6, P);
            const auto
        y_fd = central_finite_difference ([&](double T_) { return at (P, T_).born_z; }, 1e-3, T);
            const auto
        x_fd = central_finite_difference ([&](double T_) { return at (P, T_).born_y; }, 1e-3, T);
        CHECK(r.born_q == Approx { q_fd }.scale (std::fabs (q_fd)).epsilon (1e-5));
        CHECK(r.born_y == Approx { y_fd }.scale (std::fabs (y_fd)).epsilon (1e-5));
        CHECK(r.born_x == Approx { x_fd }.scale (std::fabs (x_fd)).epsilon (1e-5));
    }
}

// The isobaric heat capacity of water is (dH/dT)_P and T (dS/dT)_P: a check
// of R6's heat capacity independent of its formula, by central finite
// differences of the enthalpy and entropy, in the liquid and supercritical
// states. The finite differences are within 5e-9 of the heat capacity.
TEST_CASE("iapws_eos_t: heat capacity of water from its enthalpy and entropy")
{
    for (const auto T: {
          273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15, 1073.15
        , 1273.15
    }) // K
    for (const auto P: { 1e5, 1e7, 5e7, 1e8, 5e8, 1e9 }) // Pa
    {
        if (T < iapws::critical_temperature
            && P < std::get <0> (iapws::r6_inverse::saturation_pressure_t (T)))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            const auto
        at = [&](double T_)
        {
            return iapws_eos.compute_properties_tp (T_, P).molal_properties;
        };
            const auto
        Cp = at (T).isobaric_heat_capacity;
            const auto
        dH_dT = central_finite_difference (
              [&](double T_) { return at (T_).enthalpy; }
            , 1e-3
            , T
        );
            const auto
        dS_dT = central_finite_difference (
              [&](double T_) { return at (T_).entropy; }
            , 1e-3
            , T
        );
        CHECK(Cp == Approx { dH_dT }.epsilon (1e-6));
        CHECK(Cp == Approx { T * dS_dT }.epsilon (1e-6));
    }
}
