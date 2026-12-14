#pragma once
#include <concepts>
#include "standard_properties.hpp"
#include "detail/value.hpp"
#include "born.hpp"
#include <calculisto/h2o/johnson_norton_1991.hpp>
#include <calculisto/h2o/sverjensky_2014.hpp>
#include <calculisto/h2o/uematsu_franck_1980.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>

// Equation of state of water for the HKF model based on the IAPWS
// formulations: R6-95 (IAPWS-95) for the thermodynamic properties and, by
// default, R8-97 for the dielectric constant. The dielectric constant of the
// Born functions can be taken from Sverjensky et al. (2014), Johnson and Norton
// (1991, SUPCRT92's) or Uematsu and Franck (1980) instead, all evaluated with
// the IAPWS-95 density.

    namespace
calculisto::thermodynamics::hkf::eos_h2o
{
    // Dielectric constant of water used for the Born functions.
    enum class
dielectric_model_t
{
      iapws_r8_97       // IAPWS R8-97 (Fernández et al., 1997)
    , sverjensky_2014   // Sverjensky et al., 2014
    , johnson_norton_1991 // Johnson and Norton, 1991 (SUPCRT92's)
    , uematsu_franck_1980 // Uematsu and Franck, 1980
};

    template <std::floating_point Number>
    class
iapws_95_t
    : public equation_of_state_t <Number>
{
public:
        explicit
    iapws_95_t (dielectric_model_t model = dielectric_model_t::iapws_r8_97)
        : dielectric_model_ { model }
    {
        // Born functions at the standard temperature and pressure with this
        // dielectric model, for the reference terms of the aqueous species
        // (see properties_h2o_t).
            auto const
        ref = properties (
              h2o::iapws::r6_inverse::density_pt (
                    value_t { standard_pressure }
                  , value_t { standard_temperature }
              )
            , value_t { standard_temperature }
        );
        born_z_ref_ = ref.born_z;
        born_y_ref_ = ref.born_y;
    }

        dielectric_model_t
    dielectric_model () const noexcept
    {
        return dielectric_model_;
    }

    // Properties at a temperature (K) and a pressure (Pa). The density is
    // obtained with h2o::iapws::r6_inverse::density_pt, which selects the phase
    // with IF-97's region boundaries: below the saturation pressure, it
    // returns the vapor. For metastable liquid water (or any state that needs
    // a specific starting point), compute the density and use
    // compute_properties_dt.
        properties_h2o_t <Number>
    compute_properties_tp (
          Number const& temperature
        , Number const& pressure
    ) const override {
        return properties (
              h2o::iapws::r6_inverse::density_pt (pressure, temperature)
            , temperature
        );
    }

    // Properties at a density (kg/m3) and a temperature (K). The pressure is
    // computed from IAPWS-95. The state is the one given: no phase selection
    // is made, so metastable states are accepted.
        properties_h2o_t <Number>
    compute_properties_dt (
          Number const& density
        , Number const& temperature
    ) const noexcept {
        return properties (density, temperature);
    }

private:
    // The type of the computations: the coefficients of iapws and hkf are
    // doubles, so that a float is computed in double, then stored in Number.
        using
    value_t = detail::value_t <Number>;

        properties_h2o_t <Number>
    properties (value_t const& D, value_t const& T) const noexcept
    {
            auto const
        P = h2o::iapws::r6::pressure_dt (D, T);
            auto const
        dDdP =
            1 / h2o::iapws::r6::d_pressure_d_density_at_temperature_dt (D, T);
            auto const
        dDdT = h2o::iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            auto const
        dDdTT = h2o::iapws::r6::d2_density_d_temperature2_at_pressure_dt (D, T);
            auto const
        dDdTaP = h2o::iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            auto const
        dDd2TaP =
            h2o::iapws::r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                  D
                , T
            );
            auto const
        dDdTDaPT =
            h2o::iapws::r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                  D
                , T
            );
            auto const
        [E, dEdD, dEdT, d2EdT] = dielectric (D, T, dDdTaP, dDd2TaP, dDdTDaPT);
            auto const
        Q = born::q (E, dDdP, dEdD);
            auto const
        Z = born::z (E);
            auto const
        Y = born::y (E, dEdT, dEdD, dDdTaP);
            auto const
        X = born::x (E, d2EdT, Y);

        // /!\ The followings are molal
            auto const
        V = 1 / D * h2o::iapws::molar_mass;
            auto const
        Cp =
              h2o::iapws::r6::massic_isobaric_heat_capacity_dt (D, T)
            * h2o::iapws::molar_mass;

        //
        // If you want to understand what is going on below, you need to read
        // the appendix A of the technical report of the software
        //
        //   H2OI95: A Stand-Alone Fortran Code for Evaluating the IAPWS-95
        //   Equation-of-State Model for Water
        //
        // by Wolery, Thomas J. (2020), https://doi.org/10.11578/dc.20190408.2
        //
        // available here:
        //   https://github.com/llnl/H2OI95
        //
            auto const
        S_iapws = h2o::iapws::r6::massic_entropy_dt (D, T);
            auto const
        H_iapws = h2o::iapws::r6::massic_enthalpy_dt (D, T);
        // The entropy offset k_s (J/kg/K) of eq. (A-6), with a molar mass of
        // 18.01528 g/mol; Table A-1 rounds it to 3.51562 kJ/kg/K. The
        // entropy and the Gibbs energy must use the same offset, so that
        // S = -(dG/dT)_P.
            constexpr auto
        entropy_offset = 3.5156150e3;
            auto const
        S = (S_iapws + entropy_offset) * h2o::iapws::molar_mass;
            auto const
        H = (H_iapws - 0.000611782e3 - 15970.89538e3) * h2o::iapws::molar_mass;
            auto const
        G =
              (H_iapws - T * (S_iapws + entropy_offset) - 12110.528e3)
            * h2o::iapws::molar_mass;

            auto const
        [ g, dgdp, dgdt, dgdtt] = g_and_derivatives (
              T
            , D
            , P
            , dDdP
            , dDdT
            , dDdTT
        );

            auto const
        number = [] (value_t const& x) { return static_cast <Number> (x); };
        return properties_h2o_t <Number> {
            .molal_properties = {
                  .volume = number (V)
                , .isobaric_heat_capacity = number (Cp)
                , .entropy = number (S)
                , .enthalpy = number (H)
                , .gibbs_energy = number (G)
             }
            , .density = number (D)
            , .born_q = number (Q)
            , .born_z = number (Z)
            , .born_y = number (Y)
            , .born_x = number (X)
            , .d_density_d_pressure_at_temperature = number (dDdP)
            , .hkf_g = number (g)
            , .d_hkf_g_d_pressure_at_temperature = number (dgdp)
            , .d_hkf_g_d_temperature_at_pressure = number (dgdt)
            , .d2_hkf_g_d_temperature2_at_pressure = number (dgdtt)
            , .born_z_ref = born_z_ref_
            , .born_y_ref = born_y_ref_
        };
    }

        dielectric_model_t
    dielectric_model_;
    // Z and Y at the standard temperature and pressure. Until the constructor
    // sets them (they are computed with compute_properties_tp), SUPCRT92's
    // constants.
        Number
    born_z_ref_ = properties_h2o_t <Number> {}.born_z_ref;
        Number
    born_y_ref_ = properties_h2o_t <Number> {}.born_y_ref;

    // The dielectric constant and the derivatives the Born functions need:
    // (dE/dD)_T, (dE/dT)_D and (d2E/dT2)_P.
        struct
    dielectric_t
    {
            value_t
          E
        , dEdD
        , dEdT
        , d2EdT
        ;
    };

        dielectric_t
    dielectric (
          value_t const& D
        , value_t const& T
        , value_t const& dDdTaP
        , value_t const& dDd2TaP
        , value_t const& dDdTDaPT
    ) const noexcept {
        switch (dielectric_model_)
        {
            case dielectric_model_t::sverjensky_2014:
            {
                    namespace
                m = h2o::sverjensky_2014;
                return {
                      m::relative_permittivity_dt (D, T)
                    , m::d_relative_permittivity_d_density_at_temperature_dt (
                            D
                          , T
                      )
                    , m::d_relative_permittivity_d_temperature_at_density_dt (
                            D
                          , T
                      )
                    , m::d2_relative_permittivity_d_temperature2_at_pressure_dt (
                            D
                          , T
                          , dDdTaP
                          , dDd2TaP
                          , dDdTDaPT
                      )
                };
            }
            case dielectric_model_t::johnson_norton_1991:
            {
                    namespace
                m = h2o::johnson_norton_1991;
                return {
                      m::relative_permittivity_dt (D, T)
                    , m::d_relative_permittivity_d_density_at_temperature_dt (
                            D
                          , T
                      )
                    , m::d_relative_permittivity_d_temperature_at_density_dt (
                            D
                          , T
                      )
                    , m::d2_relative_permittivity_d_temperature2_at_pressure_dt (
                            D
                          , T
                          , dDdTaP
                          , dDd2TaP
                          , dDdTDaPT
                      )
                };
            }
            case dielectric_model_t::uematsu_franck_1980:
            {
                    namespace
                m = h2o::uematsu_franck_1980;
                return {
                      m::relative_permittivity_dt (D, T)
                    , m::d_relative_permittivity_d_density_at_temperature_dt (
                            D
                          , T
                      )
                    , m::d_relative_permittivity_d_temperature_at_density_dt (
                            D
                          , T
                      )
                    , m::d2_relative_permittivity_d_temperature2_at_pressure_dt (
                            D
                          , T
                          , dDdTaP
                          , dDd2TaP
                          , dDdTDaPT
                      )
                };
            }
            case dielectric_model_t::iapws_r8_97:
            default:
            {
                    namespace
                m = h2o::iapws::r8;
                return {
                      m::relative_permittivity_dt (D, T)
                    , m::d_relative_permittivity_d_density_at_temperature_dt (
                            D
                          , T
                      )
                    , m::d_relative_permittivity_d_temperature_at_density_dt (
                            D
                          , T
                      )
                    , m::d2_relative_permittivity_d_temperature2_at_pressure_dt (
                            D
                          , T
                          , dDdTaP
                          , dDd2TaP
                          , dDdTDaPT
                      )
                };
            }
        }
    }
};

} // namespace calculisto::thermodynamics::hkf::eos_h2o
