#pragma once
#include <concepts>
#include "database.hpp"
#include "detail/value.hpp"
#include <string>
#include <vector>
#include <cmath>
#include <cstddef>
#include <ranges>
#include <tuple>

// Equations and tables numbers refer to the paper:

// Helgeson, H. C., Kirkham, D. H., & Flowers, G. C. (1981). Theoretical
// prediction of the thermodynamic behavior of aqueous electrolytes by high
// pressures and temperatures; IV, Calculation of activity coefficients, osmotic
// coefficients, and apparent molal and standard and relative partial molal
// properties to 600 degrees C and 5kb. American journal of science, 281(10),
// 1249-1516.
// https://doi.org/10.2475/ajs.281.10.1249

// All the thermodynamic properties computed here are molal (i.e. per mole)

// WARNING: The database units are expected to be those of SUPCRT's prons92 (for
// now). In particular energies are in calorie.
// We provided the results in SI units.

    namespace
calculisto::thermodynamics::hkf
{
// Units, and the standard state: the reference state of the HKF model (T_r,
// P_r in the paper), and that of the thermochemical tables.
    inline constexpr auto
kelvin_offset = 273.15; // K, the temperature of 0 degree Celsius
    inline constexpr auto
standard_temperature = kelvin_offset + 25.; // K
    inline constexpr auto
pascal_per_bar = 1e5;
    inline constexpr auto
bar_per_pascal = 1 / pascal_per_bar;
    inline constexpr auto
standard_pressure = pascal_per_bar; // Pa

    inline constexpr auto
joule_per_calorie = 4.184;
    inline constexpr auto
calorie_per_joule = 1 / joule_per_calorie;
    inline constexpr auto
bar_cm3_per_calorie = 10 * joule_per_calorie;
    inline constexpr auto
calorie_per_bar_cm3 = 1 / bar_cm3_per_calorie;


// CODATA
// Cox, J.D.,Wagman, D.D., Medvedev, V.A. (Eds.), 1989.
// CODATA Key Values for Thermodynamics.
// CODATA Series on Thermodynamic Properties. Hemisphere, New York, p. 271.
    inline constexpr auto
h2o_standard_state_gibbs                  = -237140.; // J/mol
    inline constexpr auto
h2o_standard_state_enthalpy               = -285830.; // J/mol
    inline constexpr auto
h2o_standard_state_entropy                = 69.95;    // J/mol/K

    inline constexpr auto
gas_constant_in_cal_per_mol_per_K = 1.9872; // cal/mol/K


    namespace
detail // {{{
{
    // Table 3
        inline constexpr auto
    a_f_1 = 0.3666666e2;
        inline constexpr auto
    a_f_2 = -0.1504956e-9;
        inline constexpr auto
    a_f_3 = 0.5017997e-13;

    // Eq. 52
        constexpr auto
    f (auto const& T_in_C, auto const& P_in_bar) noexcept
    {
            using std::pow;
            auto const
        t = (T_in_C - 155) / 300;
            auto const
        p = 1000 - P_in_bar;
            auto const
        r =
              (pow (t, 4.8) + a_f_1 * pow (t, 16))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4))
        ;
        return r;
    }
        constexpr auto
    d_f_d_p (auto const& T_in_C, auto const& P_in_bar) noexcept
    {
            using std::pow;
            auto const
        t = (T_in_C - 155) / 300;
            auto const
        p = 1000 - P_in_bar;
            auto const
        r =
            - (pow (t, 4.8) + a_f_1 * pow (t, 16))
            * (3 * a_f_2 * pow (p, 2) + 4 * a_f_3 * pow (p, 3))
        ;
        return r;
    }
        constexpr auto
    d_f_d_t (auto const& T_in_C, auto const& P_in_bar) noexcept
    {
            using std::pow;
            auto const
        t = (T_in_C - 155.) / 300;
            auto const
        p = 1000. - P_in_bar;
        return
              (4.8 * pow (t, 3.8) + 16 * a_f_1 * pow (t, 15))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4)) / 300
        ;
    }
        constexpr auto
    d2_f_d_t2 (auto const& T_in_C, auto const& P_in_bar) noexcept
    {
            using std::pow;
            auto const
        t = (T_in_C - 155.) / 300;
            auto const
        p = 1000. - P_in_bar;
        return
              (4.8 * 3.8 * pow (t, 2.8) + 16 * 15 * a_f_1 * pow (t, 14))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4)) / 300 / 300
        ;
    }

    // Table 2
        inline constexpr auto
    a_g_1 = -0.2037662e1;
        inline constexpr auto
    a_g_2 = 0.5747000e-2;
        inline constexpr auto
    a_g_3 = -0.6557892e-5;
        inline constexpr auto
    b_g_1 = 0.6107361e1;
        inline constexpr auto
    b_g_2 = -0.1074377e-1;
        inline constexpr auto
    b_g_3 = 0.1268348e-4;

    // Eq. 50
        constexpr auto
    a_g (auto const& T_in_C) noexcept
    {
        return a_g_1 + a_g_2 * T_in_C + a_g_3 * T_in_C * T_in_C;
    }
        constexpr auto
    d_a_g_d_t (auto const& T_in_C) noexcept
    {
        return a_g_2 + 2 * a_g_3 * T_in_C;
    }
        constexpr auto
    d2_a_g_d_t2 ([[maybe_unused]] auto const& T_in_C) noexcept
    {
        return 2 * a_g_3;
    }
    // Eq. 51
        constexpr auto
    b_g (auto const& T_in_C) noexcept
    {
        return b_g_1 + b_g_2 * T_in_C + b_g_3 * T_in_C * T_in_C;
    }
        constexpr auto
    d_b_g_d_t (auto const& T_in_C) noexcept
    {
        return b_g_2 + 2 * b_g_3 * T_in_C;
    }
        constexpr auto
    d2_b_g_d_t2 ([[maybe_unused]] auto const& T_in_C) noexcept
    {
        return 2 * b_g_3;
    }
    // Eq. 49
        constexpr auto
    g (
          auto const& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
    ) noexcept
    {
            using std::pow;
            auto const
        a = a_g (T_in_C);
            auto const
        b = b_g (T_in_C);
            auto const
        r = a * pow (1 - D_in_g_per_cm3, b);

        // f is only defined for 155 <= T <= 355 °C and P <= 1000 bar
        // (Shock et al., 1992)
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000)
        {
            return r;
        }
            auto const
        f_ = f (T_in_C, P_in_bar);
        return r - f_;
    }
        constexpr auto
    d_g_d_t (
          auto const& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& d_D_in_g_per_cm3_d_T_in_C
    ) noexcept
    {
            using std::log, std::pow;
            auto const
        a = a_g (T_in_C);
            auto const
        b = b_g (T_in_C);
            auto const
        r = pow (1 - D_in_g_per_cm3, b - 1) * (
              (1 - D_in_g_per_cm3) * d_a_g_d_t (T_in_C)
            + a
            * (1 - D_in_g_per_cm3)
            * d_b_g_d_t (T_in_C)
            * log (1 - D_in_g_per_cm3)
            - a * b * d_D_in_g_per_cm3_d_T_in_C
        );
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - d_f_d_t (T_in_C, P_in_bar);
    }
        constexpr auto
    d2_g_d_t2 (
          auto const& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& d_D_in_g_per_cm3_d_T_in_C
        , auto const& d2_D_in_g_per_cm3_d_T_in_C2
    ) noexcept
    {
            using std::log, std::pow;
            auto const
        a = a_g (T_in_C);
            auto const
        b = b_g (T_in_C);
            auto const
        da = d_a_g_d_t (T_in_C);
            auto const
        db = d_b_g_d_t (T_in_C);
            auto const
        d2a = d2_a_g_d_t2 (T_in_C);
            auto const
        d2b = d2_b_g_d_t2 (T_in_C);
            auto const
        log1d = log (1 - D_in_g_per_cm3);
            auto
        r = pow (1. - D_in_g_per_cm3, b - 2) * (
              pow (1. - D_in_g_per_cm3, 2) * (
                d2a
                + 2 * da * db * log1d
                + a * pow (db, 2) * pow (log1d, 2)
                + a * d2b * log1d
              )
            - (1 - D_in_g_per_cm3) * (
                  2 * da * b * d_D_in_g_per_cm3_d_T_in_C
                + 2 * a * db * d_D_in_g_per_cm3_d_T_in_C * (b * log1d + 1)
                + a * b * d2_D_in_g_per_cm3_d_T_in_C2
              )
            + a * b * (b - 1) * pow (d_D_in_g_per_cm3_d_T_in_C, 2)
        );
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - d2_f_d_t2 (T_in_C, P_in_bar);
    }
        constexpr auto
    d_g_d_d (
          auto const& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& /*P_in_bar*/
    ) noexcept
    {
            using std::pow;
            auto const
        a = a_g (T_in_C);
            auto const
        b = b_g (T_in_C);
            auto const
        r = -a * b * pow (1. - D_in_g_per_cm3, b - 1);
        return r;
    }
        constexpr auto
    d_g_d_p (
          auto const& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& dDdP

    ) noexcept
    {
            auto const
        r = d_g_d_d (T_in_C, D_in_g_per_cm3, P_in_bar) * dDdP;
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - d_f_d_p (T_in_C, P_in_bar);
    }
    // Eq. 81
        constexpr auto
    Cp (auto T, auto a, auto b, auto c) noexcept
    {
            auto const
        r = a + b * T + c / T / T;
        return r;
    }
        constexpr auto
    int_Cp_dT (auto T1, auto T2, auto a, auto b, auto c) noexcept
    {
        return
              a * (T2 - T1)
            + b / 2 * (T2 * T2 - T1 * T1)
            - c * (1 / T2 - 1 / T1)
        ;
    }
        constexpr auto
    int_Cp_dlnT (auto T1, auto T2, auto a, auto b, auto c) noexcept
    {
            using std::log;
        return
              a * log (T2 / T1)
            + b * (T2 - T1)
            - c / 2 * (1 / T2 / T2 - 1 / T1 / T1)
        ;
    }
} // }}} namespace detail

    template <std::floating_point Number>
    struct
properties_h2o_t;

// Born coefficient omega of an aqueous species and its derivatives, as in
// SUPCRT92's omeg92 (Johnson et al., 1992, eqs. 55, 56, 63-65): the tuple
// (omega, d omega / d P at T, d omega / d T at P, d2 omega / d T2 at P), in
// the units of the database (cal/mol) per bar and per K. h2o_properties gives
// HKF's g function of the water and its derivatives (properties_h2o_t).
// omega is constant for the neutral species and H+.
    template <std::floating_point Number>
    constexpr auto
born_coefficient_and_derivatives (
      data_aqueous_species_t const& data
    , properties_h2o_t <Number> const& h2o_properties
) noexcept
{
        using std::fabs, std::pow;
        using
    value_t = detail::value_t <Number>;
        using
    result_t = std::tuple <value_t, value_t, value_t, value_t>;
    if (data.charge == 0 or data.name == "H+")
    {
        return result_t {
              data.omega
            , 0.
            , 0.
            , 0.
        };
    }
        constexpr auto
    eta = 0.166027e6; // Å.cal.mol-1
        auto const
    re_ref = pow (data.charge, 2)
        / (data.omega / eta + data.charge / 3.082)
    ;
        auto const
    g = h2o_properties.hkf_g;
        auto const
    r = re_ref + fabs (data.charge) * g;
        auto const
    omega = eta *
        (pow (data.charge, 2) / r - data.charge / (3.082 + g))
    ;
        auto const
    domegadp = eta * (
          -fabs (pow (data.charge, 3)) / pow (r, 2)
        + data.charge / pow (3.082 + g, 2)
    ) * h2o_properties.d_hkf_g_d_pressure_at_temperature;
        auto const
    dgdt = h2o_properties.d_hkf_g_d_temperature_at_pressure;
        auto const
    domegadt = -eta * (
          fabs (pow (data.charge, 3)) / pow (r, 2)
        - data.charge / pow (3.082 + g, 2)
    ) * dgdt;
        auto const
    domegadtt =
          2 * eta * (
                pow (data.charge, 4) / pow (r, 3)
              - data.charge / pow (3.082 + g, 3)
          ) * dgdt * dgdt
        - eta * (
              fabs (pow (data.charge, 3)) / pow (r, 2)
            - data.charge / pow (3.082 + g, 2)
        ) * h2o_properties.d2_hkf_g_d_temperature2_at_pressure
    ;

    return result_t {
          omega
        , domegadp
        , domegadt
        , domegadtt
    };
}


// WARNING: Input: in S.I. units, output in HKF units (bar, cal, etc.)
    constexpr auto
g_and_derivatives (
      std::floating_point auto const& temperature
    , std::floating_point auto const& density
    , std::floating_point auto const& pressure
    , std::floating_point auto const& d_density_d_pressure_at_temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
    , std::floating_point auto const& d2_density_d_temperature2_at_pressure
) noexcept
{
        using
    value_t = detail::value_t <
          decltype (temperature)
        , decltype (density)
        , decltype (pressure)
        , decltype (d_density_d_pressure_at_temperature)
        , decltype (d_density_d_temperature_at_pressure)
        , decltype (d2_density_d_temperature2_at_pressure)
    >;
        using
    result_t = std::tuple <value_t, value_t, value_t, value_t>;
    if (density >= 1000) return result_t {};
        auto const
    T_in_C = temperature - kelvin_offset;
        auto const
    D_in_g_per_cm3 = density * 1e-3;
        auto const
    P_in_bar = pressure * bar_per_pascal;
        auto const
    dDdP = d_density_d_pressure_at_temperature * 1e-3 / bar_per_pascal;
        auto const
    dDdT = d_density_d_temperature_at_pressure * 1e-3;
        auto const
    dDdTT = d2_density_d_temperature2_at_pressure * 1e-3;

    return result_t {
          detail::g      (T_in_C, D_in_g_per_cm3, P_in_bar)
        , detail::d_g_d_p  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdP)
        , detail::d_g_d_t  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdT)
        , detail::d2_g_d_t2 (T_in_C, D_in_g_per_cm3, P_in_bar, dDdT, dDdTT)
    };
}

    template <std::floating_point Number>
    struct
molal_properties_t
{
        Number
      volume
    , isobaric_heat_capacity
    , entropy
    , enthalpy
    , gibbs_energy
    ;
        constexpr auto&
    operator += (molal_properties_t const& other) noexcept
    {
        volume                 += other.volume;
        isobaric_heat_capacity += other.isobaric_heat_capacity;
        entropy                += other.entropy;
        enthalpy               += other.enthalpy;
        gibbs_energy           += other.gibbs_energy;
        return *this;
    }
        constexpr auto
    operator * (Number a) const noexcept
    {
        return molal_properties_t {
              volume                 * a
            , isobaric_heat_capacity * a
            , entropy                * a
            , enthalpy               * a
            , gibbs_energy           * a
        };
    }
};


    template <std::floating_point Number>
    struct
properties_h2o_t
{

        molal_properties_t <Number>
    molal_properties;
        Number
      density
    , born_q
    , born_z
    , born_y
    , born_x
    , d_density_d_pressure_at_temperature
    , hkf_g
    , d_hkf_g_d_pressure_at_temperature
    , d_hkf_g_d_temperature_at_pressure
    , d2_hkf_g_d_temperature2_at_pressure
    ;
    // Born functions Z and Y (1/K) of the same water model at the standard
    // temperature and pressure: the reference terms omega_ref (Z_ref + 1) and
    // omega_ref Y_ref of the aqueous species cancel there only if they are
    // those of the model that gives born_z and born_y. eos_h2o::iapws_95_t
    // sets them from its own dielectric model. The defaults are SUPCRT92's
    // constants (sup92d.f, Johnson-Norton dielectric constant), for water
    // properties built by hand from SUPCRT92's.
        Number
    born_z_ref = static_cast <Number> (-0.1278034682e-1);
        Number
    born_y_ref = static_cast <Number> (-0.5798650444e-4);
};

// The equations of state of water, with their dielectric constants, that
// give the properties the aqueous species need.
    namespace
eos_h2o
{
    template <std::floating_point Number>
    class
equation_of_state_t
{
public:
        virtual
        properties_h2o_t <Number>
    compute_properties_tp (
          Number const& temperature
        , Number const& pressure
    ) const = 0;
};
} // namespace eos_h2o

// Standard molal properties of a single mineral, gas or aqueous species.
// These are public so that a client can evaluate the properties of the water
// once, at a given temperature and pressure, and reuse them for every species.

// Thermodynamic properties of minerals
// Eqs. 77-81
    constexpr auto
compute_properties (
      data_mineral_t const& data
    , std::floating_point auto const& temperature
    , std::floating_point auto const& pressure
) noexcept
{
        using std::log;
        using
    value_t = detail::value_t <decltype (temperature), decltype (pressure)>;
    // The state, and the standard state, in the paper's notation and units.
        auto const&
    T = temperature; // K
        auto const&
    P = pressure; // Pa
        constexpr auto
    T_r = standard_temperature; // K
        constexpr auto
    P_r = standard_pressure * bar_per_pascal; // bar
    // As SUPCRT92's minspc and its subroutines (reac92d.f): getphr, getCpr,
    // Cptrms, Vterms, pttrms and quartz. Tmax (stored after the transition
    // temperatures, in T[ntran]) only limits the validity of the heat
    // capacity coefficients: like SUPCRT92, the heat capacity is integrated
    // up to T beyond it.
        auto const
    P_in_bar = P * bar_per_pascal;
        auto const
    ntran = data.max_phase_transition_count;

    // getphr: phase region at P and T (1 to ntran + 1), the transition
    // temperatures depending on pressure through dP/dT.
        std::size_t
    phase_region = 1;
    for (std::size_t i = 0; i < ntran; ++i)
    {
            auto const
        T_transition_at_P = data.dP_dT[i] == 0
            ? data.T[i]
            : data.T[i] + (P_in_bar - P_r) / data.dP_dT[i];
        if (T <= T_transition_at_P) break;
        phase_region = i + 2;
    }

    // getCpr and Cptrms: heat capacity region at 1 bar, and the integrals of
    // the heat capacity from T_r to T, segment by segment.
        std::size_t
    Cp_region = 1;
    for (std::size_t i = 0; i < ntran; ++i)
    {
        if (T > data.T[i]) ++Cp_region;
    }
        auto
    int_Cp_dT = value_t {};
        auto
    int_Cp_dlnT = value_t {};
    for (std::size_t i = 0; i < Cp_region; ++i)
    {
            auto const
        Ta = i == 0 ? T_r : data.T[i - 1];
            auto const
        Tb = i == Cp_region - 1 ? T : data.T[i];
        int_Cp_dT += detail::int_Cp_dT (
              Ta
            , Tb
            , data.a[i]
            , data.b[i]
            , data.c[i]
        );
        int_Cp_dlnT += detail::int_Cp_dlnT (
              Ta
            , Tb
            , data.a[i]
            , data.b[i]
            , data.c[i]
        );
    }
        auto
    Cp = detail::Cp (
          T
        , data.a[Cp_region - 1]
        , data.b[Cp_region - 1]
        , data.c[Cp_region - 1]
    );

    // Vterms: volume of the phase region, and its pressure integral, across
    // the phase boundaries when they depend on pressure.
        auto
    V = value_t { data.V };
    for (std::size_t i = 0; i < phase_region - 1; ++i)
    {
        V += data.DVt[i];
    }
        auto
    int_V_dP = V * (P_in_bar - P_r) * calorie_per_bar_cm3;
    if (
            ntran > 0
        and data.dP_dT[0] != 0
        and T > data.T[0]
        and not (ntran == 1 and phase_region == 2)
        and not (ntran == 2 and phase_region == 3)
        and not (ntran == 2 and phase_region == 2 and T < data.T[1])
    ){
        if (ntran == 1 or (phase_region == 1 and T < data.T[1]))
        {
                auto const
            P_transition_1 = P_r + (T - data.T[0]) * data.dP_dT[0];
            int_V_dP = calorie_per_bar_cm3 * (
                  data.V * (P_in_bar - P_r)
                + data.DVt[0] * (P_transition_1 - P_r)
            );
        }
        else
        {
                auto const
            P_transition_2 = P_r + (T - data.T[1]) * data.dP_dT[1];
            if (phase_region == 2)
            {
                int_V_dP = calorie_per_bar_cm3 * (
                      (data.V + data.DVt[0]) * (P_in_bar - P_r)
                    + data.DVt[1] * (P_transition_2 - P_r)
                );
            }
            else
            {
                    auto const
                P_transition_1 = P_r + (T - data.T[0]) * data.dP_dT[0];
                int_V_dP = calorie_per_bar_cm3 * (
                      data.V * (P_in_bar - P_r)
                    + data.DVt[0] * (P_transition_1 - P_r)
                    + data.DVt[1] * (P_transition_2 - P_r)
                );
            }
        }
    }

    // pttrms: enthalpies of the transitions crossed.
    //
    // WARNING: paper-code inconsistency. In Johnson et al. (1992, eqs. 78-80),
    // the enthalpy terms sum over the transitions crossed when heating at
    // P_r (phi_T, i.e. Cp_region - 1); SUPCRT92's pttrms sums over those of
    // the phase region at P and T (phase_region - 1). They differ when a
    // transition crossed at P_r is crossed back by compression at T (dP/dT
    // > 0): then the code omits DH_t (1 - T/T_t). Only ferrosilite, quartz and
    // enstatite have dP/dT != 0 in SUPCRT92's database; within 0-1000 C and
    // 1-5000 bar, the difference reaches 43 cal/mol (quartz, 700 C, 4850 bar),
    // 0.01 in log K. We follow the code (the reference results are
    // SUPCRT92's).
    //
    // The volume terms (Vterms) are consistent with the paper: its
    // int_{P_r}^{P} V dP - sum int_{P_t,T}^{P} DV_t dP, with V the volume of
    // the phase stable at P_r and T, is the code's V_{P_r,T_r} (P - P_r) +
    // sum DV_t (P_t,T - P_r).
        auto
    S_transitions = value_t {};
        auto
    H_transitions = value_t {};
        auto
    G_transitions = value_t {};
    for (std::size_t i = 0; i < phase_region - 1; ++i)
    {
        S_transitions += data.DHt[i] / data.T[i];
        H_transitions += data.DHt[i];
        G_transitions += data.DHt[i] * (1 - T / data.T[i]);
    }

        auto
    S = data.S + int_Cp_dlnT + S_transitions;
        auto
    H = data.DH + int_Cp_dT + int_V_dP + H_transitions;
        auto
    G = data.DG - data.S * (T - T_r) + int_Cp_dT - T * int_Cp_dlnT
        + int_V_dP + G_transitions;
    // Adjust for quartz compressibility
    if (data.name == "QUARTZ" || data.name == "COESITE")
    {
        H -= int_V_dP;
        G -= int_V_dP;
            constexpr auto
        VPrTra = 22.688e0;
            constexpr auto
        Vdiff = 2.047e0;
            constexpr auto
        k = 38.5;
            constexpr auto
        VPtTta = 0.23348e2;
            constexpr auto
        VPrTtb = 0.2372e2;
        // The entropy of the alpha-beta transition, from the Clapeyron
        // relation of the volumes of the transition and its slope k: then
        // S = -dG/dT. SUPCRT92 uses 0.342 (and its database's DH_t / T_t is
        // 0.34199), 3.0e-4 cal/mol/K less than 0.3423 (see below).
            constexpr auto
        Stran = calorie_per_bar_cm3 * k * (VPrTtb - VPtTta);
            constexpr auto
        ca = -0.4973e-4;
            auto const
        Ttran = data.T[0];
        // Helgeson et al. (1978), eqs. 112 and 113, of which SUPCRT92's
        // constants, 549.824 and 0.65995, are roundings: exact, they make
        // S = -dG/dT and Cp = T dS/dT hold to rounding.
            auto const
        aa = Ttran - P_r / k - T_r;
            constexpr auto
        ba = VPtTta - VPrTra + ca * P_r;

            auto const
        phase = (
               T <= Ttran
            || P_in_bar >= P_r + k * (T - data.T[0])
        ) ? 1 : 2;
            auto const
        [ P_star, S_star ] = [&] () -> std::tuple <value_t, value_t>
        {
            if (T <= data.T[0])
            {
                return std::tuple { P_r, 0. };
            }
            if (phase == 2)
            {
                return std::tuple { P_in_bar, 0. };
            }
            return std::tuple { P_r + k * (T - Ttran), Stran };
        } ();
        V = (phase == 2) ? VPrTtb : (
            VPrTra
            + ca * (P_in_bar - P_r)
            + (VPtTta - VPrTra - ca * (P_in_bar - P_r)) * (T - T_r)
                /
            (Ttran + (P_in_bar - P_r) / k - T_r)
        );
            auto const
        GVterm = [&] ()
        {
            if (data.name == "COESITE")
            {
                V -= Vdiff;
                return calorie_per_bar_cm3 * (
                      (VPrTra - Vdiff) * (P_in_bar - P_star)
                    + (VPrTtb - Vdiff) * (P_star - P_r)
                    - 0.5 * ca * (
                          2 * P_r * (P_in_bar - P_star)
                        - (P_in_bar * P_in_bar - P_star * P_star)
                      )
                    - ca * k * (T - T_r) * (P_in_bar - P_star)
                    + k * (ba + aa * ca * k) * (T - T_r)
                    * log ((aa + P_in_bar / k) / (aa + P_star / k))
                );
            }
            return calorie_per_bar_cm3 * (
                  VPrTra * (P_in_bar - P_star)
                + VPrTtb * (P_star - P_r)
                - 0.5 * ca * (
                      2 * P_r * (P_in_bar - P_star)
                    - (P_in_bar * P_in_bar - P_star * P_star)
                  )
                - ca * k * (T - T_r) * (P_in_bar - P_star)
                + k * (ba + aa * ca * k) * (T - T_r)
                * log ((aa + P_in_bar / k) / (aa + P_star / k))
            );
        } ();
            auto const
        SVterm = calorie_per_bar_cm3 * (
            - k
            * (ba + aa * ca * k)
            * log ((aa + P_in_bar / k) / (aa + P_star / k))
            + ca * k * (P_in_bar - P_star)
        ) - S_star
        ;
        G = G + GVterm;
        S = S + SVterm;
        H = H + GVterm + T * SVterm;
        // WARNING: deliberate difference with SUPCRT92. Helgeson et al. (1978,
        // eq. 105) take the volume of alpha-quartz linear in T, hence
        // dCp/dP = -T d2V/dT2 = 0, and SUPCRT92 gives the heat capacity at
        // P_r. Between the transition at P_r (T_t) and that at P, quartz is
        // beta at P_r and alpha at P: the pressure integral crosses the
        // transition at P* = P_r + k (T - T_t), which depends on T, and
        // SVterm with it. The heat capacity of the model (T dS/dT = dH/dT)
        // adds T dSVterm/dT to that at P_r: 0.99 cal/mol/K (6 %) at 600 C,
        // where SUPCRT92 gives 16.10. Elsewhere, P* doesn't depend on T.
        if (phase == 1 and T > Ttran)
        {
            Cp += T * calorie_per_bar_cm3 * k * (
                (ba + aa * ca * k) / (aa + P_star / k) - ca * k
            );
        }
    }
    // Back to SI
    return molal_properties_t <value_t> {
          V * 1e-6
        , Cp * joule_per_calorie
        , S * joule_per_calorie
        , H * joule_per_calorie
        , G  * joule_per_calorie
    };
}

// Thermodynamic properties of gases
// Same as for minerals except no phase transition
    constexpr auto
compute_properties (
      data_gas_t const& data
    , std::floating_point auto const& temperature
    , std::floating_point auto const& pressure
) noexcept
{
        using
    value_t = detail::value_t <decltype (temperature), decltype (pressure)>;
    // The state, and the standard state, in the paper's notation and units.
        auto const&
    T = temperature; // K
        auto const&
    P = pressure; // Pa
        constexpr auto
    T_r = standard_temperature; // K
        constexpr auto
    P_r = standard_pressure * bar_per_pascal; // bar
        auto const
    P_in_bar = P * bar_per_pascal;
        auto const
    V = data.V;
        auto const
    S =
          data.S
        + detail::int_Cp_dlnT (T_r, T, data.a, data.b, data.c)
    ;
        auto const
    int_V_dP = data.V * (P_in_bar - P_r) * calorie_per_bar_cm3;
        auto const
    H =
          data.DH
        + detail::int_Cp_dT (T_r, T, data.a, data.b, data.c)
        + int_V_dP
    ;
        auto const
    G =
          data.DG
        - data.S * (T - T_r)
        + detail::int_Cp_dT (T_r, T, data.a, data.b, data.c)
        - detail::int_Cp_dlnT (T_r, T, data.a, data.b, data.c) * T
        + int_V_dP
    ;
        auto const
    Cp = detail::Cp (
          T
        , data.a
        , data.b
        , data.c
    );
    // Back to SI
    return molal_properties_t <value_t> {
          V  * 1e-6
        , Cp * joule_per_calorie
        , S  * joule_per_calorie
        , H  * joule_per_calorie
        , G  * joule_per_calorie
    };
}

// Thermodynamic properties of aqueous species
    template <std::floating_point Number>
    constexpr auto
compute_properties (
      data_aqueous_species_t const& data
    , std::floating_point auto const& temperature
    , std::floating_point auto const& pressure
    , properties_h2o_t <Number> const& h2o_properties
) noexcept
{
        using std::log, std::pow;
        using
    value_t = detail::value_t <
          decltype (temperature)
        , decltype (pressure)
        , Number
    >;
    // The state, and the standard state, in the paper's notation and units.
        auto const&
    T = temperature; // K
        auto const&
    P = pressure; // Pa
        constexpr auto
    T_r = standard_temperature; // K
        constexpr auto
    P_r = standard_pressure * bar_per_pascal; // bar
        auto const
    P_in_bar = P * bar_per_pascal;
    // V, eq. 45
        constexpr auto
    Psi = 2600.;
        constexpr auto
    Omega = 228.;
        auto const
    P_plus_Psi = P_in_bar + Psi; // bar
        auto const
    P_r_plus_Psi = P_r + Psi; // bar
        auto const
    T_minus_Omega = T - Omega; // K
        auto const
    T_r_minus_Omega = T_r - Omega; // K
        auto const
    [
          omega
        , domegadp
        , domegadt
        , domegadtt
    ] = born_coefficient_and_derivatives (data, h2o_properties);
        auto const
    Q = h2o_properties.born_q;
        auto const
    Z = h2o_properties.born_z;
        auto const
    Y = h2o_properties.born_y;
        auto const
    X = h2o_properties.born_x;
        auto const
    V = bar_cm3_per_calorie * (
          data.a_1
        + data.a_2 / P_plus_Psi
        + data.a_3 / T_minus_Omega
        + data.a_4 / P_plus_Psi / T_minus_Omega
        - omega * Q * pascal_per_bar // Q: 1/Pa to 1/bar
        - (Z + 1) * domegadp
    );
    // Cp, eq. 62
        auto const
    Cp =
          data.c_1 + data.c_2 / pow (T_minus_Omega, 2)
        - 2 * T / pow (T_minus_Omega, 3) * (
              data.a_3 * (P_in_bar - 1)
            + data.a_4 * log ((P_in_bar + Psi) / (Psi + 1))
          )
        + omega * T * X
        + 2 * T * Y * domegadt
        + T * (Z + 1) * domegadtt
    ;
    // Born functions at the standard temperature and pressure, from the same
    // water model as Z and Y (see properties_h2o_t).
        auto const
    Y_at_Pr_Tr = h2o_properties.born_y_ref;
        auto const
    Z_at_Pr_Tr = h2o_properties.born_z_ref;
    // S, eq. 61
        auto const
    S =
          data.S
        + data.c_1 * log (T / T_r)
        - data.c_2 / Omega * (
              1 / T_minus_Omega
            - 1 / T_r_minus_Omega
            + 1 / Omega * log (T_r * T_minus_Omega / T / T_r_minus_Omega)
          )
        + pow (1 / T_minus_Omega, 2) * (
              data.a_3 * (P_in_bar - P_r)
            + data.a_4 * log (P_plus_Psi / P_r_plus_Psi)
          )
        + omega * Y
        + (Z + 1) * domegadt
        - data.omega * Y_at_Pr_Tr
    ;
    // H, eq. 60
        auto const
    H =
          data.DH
            // WARNING: Paper-code inconsistency here
            // Paper: -c_1(T - T_r)
            // Code:  +c_1(T - T_r)
            // Paper: eq. 60
            // Code: reac92d.f:783
        + data.c_1 * (T - T_r)
        - data.c_2 * (1 / T_minus_Omega - 1 / T_r_minus_Omega)
        + data.a_1 * (P_in_bar - P_r)
        + data.a_2 * log (P_plus_Psi / P_r_plus_Psi)
        + (2 * T - Omega) / pow (T_minus_Omega, 2) * (
              data.a_3 * (P_in_bar - P_r)
            + data.a_4 * log (P_plus_Psi / P_r_plus_Psi)
          )
        - omega * (Z + 1)
        + omega * T * Y
        + T * (Z + 1) * domegadt
        + data.omega * (Z_at_Pr_Tr + 1)
        - data.omega * T_r * Y_at_Pr_Tr
    ;
    // G, eq. 59
        auto const
    G =
          data.DG
        - data.S * (T - T_r)
            // WARNING: Paper-code inconsistency here
            // Paper: (T * log (T / T_r) - T - T_r)
            // Code:  (T * log (T / T_r) - T + T_r)
            // Paper: eq. 59
            // Code: reac92d.f:794
        - data.c_1 * (T * log (T / T_r) - T + T_r)
        + data.a_1 * (P_in_bar - P_r)
        + data.a_2 * log (P_plus_Psi / P_r_plus_Psi)
        - data.c_2 * (
              (1 / T_minus_Omega - 1 / T_r_minus_Omega)
            * -T_minus_Omega
            / Omega
            - T / Omega / Omega
            * log (T_r * T_minus_Omega / T / T_r_minus_Omega)
          )
        + 1 / T_minus_Omega * (
              data.a_3 * (P_in_bar - P_r)
            + data.a_4 * log (P_plus_Psi / P_r_plus_Psi)
          )
        - omega * (Z + 1)
        + data.omega * (Z_at_Pr_Tr + 1)
        + data.omega * Y_at_Pr_Tr * (T - T_r)
    ;
    // Back to SI
    return molal_properties_t <value_t> {
          V * 1e-6
        , Cp * joule_per_calorie
        , S * joule_per_calorie
        , H * joule_per_calorie
        , G  * joule_per_calorie
    };
}

    struct
component_t
{
        std::string
    name;
        double
    coefficient;
};

    struct
reaction_t
{
        std::string
    title;
        std::vector <component_t>
    minerals;
        std::vector <component_t>
    gases;
        std::vector <component_t>
    aqueous_species;
        double
    h2o;
};

    struct
reaction_data_t
{
    // NOTE: we copy the data from the DB
        std::vector <data_mineral_t>
    minerals;
        std::vector <data_gas_t>
    gases;
        std::vector <data_aqueous_species_t>
    aqueous_species;
};

    template <std::floating_point Number>
    struct
reaction_properties_t
{
        std::vector <molal_properties_t <Number>>
    minerals;
        std::vector <molal_properties_t <Number>>
    gases;
        std::vector <molal_properties_t <Number>>
    aqueous_species;
        properties_h2o_t <Number>
    h2o;
        molal_properties_t <Number>
    reaction;
};

    inline auto
get_reaction_data (
      reaction_t const& reaction
    , database_t const& database
){
        auto
    r = reaction_data_t {};
    for (auto const& mineral: reaction.minerals)
    {
            auto const
        data = database.get_mineral (mineral.name);
        r.minerals.emplace_back (data);
    }
    for (auto const& gas: reaction.gases)
    {
            auto const
        data = database.get_gas (gas.name);
        r.gases.emplace_back (data);
    }
    for (auto const& aqueous_species: reaction.aqueous_species)
    {
            auto const
        data = database.get_aqueous_species (aqueous_species.name);
        r.aqueous_species.emplace_back (data);
    }
    return r;
}

    template <std::floating_point Number>
    constexpr auto
compute_properties (
      reaction_t const& reaction
    , reaction_data_t const& reaction_data
    , std::floating_point auto const& temperature
    , std::floating_point auto const& pressure
    , eos_h2o::equation_of_state_t <Number> const& eos_h2o
){
        using std::views::zip;
        auto
    r = reaction_properties_t <Number> {};
    r.h2o = eos_h2o.compute_properties_tp (temperature, pressure);
    r.reaction = { 0, 0, 0, 0, 0 };
    for (
          auto const& [mineral, data]
        : zip (reaction.minerals, reaction_data.minerals)
    )
    {
            auto const
        properties = compute_properties (data, temperature, pressure);
        r.minerals.emplace_back (properties);
        r.reaction += properties * mineral.coefficient;
    }
    for (auto const& [gas, data]: zip (reaction.gases, reaction_data.gases))
    {
            auto const
        properties = compute_properties (data, temperature, pressure);
        r.gases.emplace_back (properties);
        r.reaction += properties * gas.coefficient;
    }
    for (
          auto const& [aqueous_species, data]
        : zip (reaction.aqueous_species, reaction_data.aqueous_species)
    )
    {
            auto const
        properties = compute_properties (
              data
            , temperature
            , pressure
            , r.h2o
        );
        r.aqueous_species.emplace_back (properties);
        r.reaction += properties * aqueous_species.coefficient;
    }
    r.reaction += r.h2o.molal_properties * reaction.h2o;
    return r;
}
} // namespace calculisto::thermodynamics::hkf
