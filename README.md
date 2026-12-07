# calculisto::hkf
A C++23 header-only library computing the standard molal thermodynamic
properties of aqueous species, minerals and gases, and of the reactions
between them, at high pressure and temperature: the revised
Helgeson-Kirkham-Flowers (HKF) equation of state of aqueous species, and the
models and database of [SUPCRT92][supcrt92].

## Contents
The headers are in `include/calculisto/hkf`, and the names in
`calculisto::thermodynamics::hkf`:
- `standard_properties.hpp`: the properties (volume, isobaric heat capacity,
  entropy, enthalpy, Gibbs energy) of a mineral, a gas or an aqueous species,
  and those of a reaction (`compute_properties`); the properties of water the
  aqueous species need (`properties_h2o_t`), and the interface of an
  equation of state of water that gives them (`equation_of_state_h2o_t`).
- `eos_h2o_iapws.hpp`: that equation of state of water from the IAPWS
  formulations (`iapws_eos_t`): IAPWS-95 for the thermodynamic properties and,
  by default, R8-97 for the dielectric constant of the Born functions, or one
  of the dielectric constants below (`dielectric_model_t`).
- `database.hpp`: the data of the species, and the interface of a database
  (`database_t`); `database_supcrt92_prons.hpp`: SUPCRT92's database,
  sprons92.dat (`database::supcrt92_prons`).
- `born.hpp`: the Born functions Q, Z, Y and X (`born`).
- `dielectric_constant_johnson_norton_1991.hpp` (SUPCRT92's),
  `dielectric_constant_sverjensky_2014.hpp`,
  `dielectric_constant_uematsu_franck_1980.hpp`: dielectric constants of water,
  in density and temperature (`dielectric_constant::johnson_norton_1991`, ...).
- `eos_h2o_zhang_duan_2005.hpp`: the equation of state of water of Zhang and
  Duan (2005), in `calculisto::thermodynamics::eos::water::zhang_2005`.

The header `hkf.hpp` includes them all.

[doc/models.md](doc/models.md) describes the models, their references, how
they were checked against SUPCRT92, and where hkf's results differ from
SUPCRT92's, and why.

## Usage
The units are those of the SI: K, Pa, kg/m3, m3/mol, J/mol, J/mol/K. The
database is in SUPCRT92's units (cal, bar, cm3).

```cpp
#include <calculisto/hkf/hkf.hpp>
#include <cmath>
#include <cstdio>
    namespace
hkf = calculisto::thermodynamics::hkf;

    int
main ()
{
    // The solubility of quartz, QUARTZ = SiO2,aq, at 300 °C and 500 bar,
    // with the water of IAPWS-95 and the dielectric constant of R8-97.
        auto const
    reaction = hkf::reaction_t {
          .title = "quartz solubility"
        , .minerals = { { "QUARTZ", -1. } }
        , .gases = {}
        , .aqueous_species = { { "SiO2,aq", 1. } }
        , .h2o = 0.
    };
        auto const
    data = hkf::get_reaction_data (reaction, hkf::database::supcrt92_prons);
        auto const
    T = 273.15 + 300.; // K
        auto const
    P = 500e5; // Pa
        auto const
    properties = hkf::compute_properties (
          reaction
        , data
        , T
        , P
        , hkf::iapws_eos_t <double> {}
    );
        auto const
    gas_constant = 8.314462618; // J/mol/K
        auto const
    log_k =
        -properties.reaction.gibbs_energy / (gas_constant * T * std::log (10.));
    std::printf (
          "water: %.2f kg/m3, SiO2,aq: %.1f J/mol, log K = %.3f\n"
        , properties.h2o.density
        , properties.aqueous_species[0].gibbs_energy
        , log_k
    );
}
```
prints `water: 776.48 kg/m3, SiO2,aq: -850228.0 J/mol, log K = -1.947`.

To compute many species at the same temperature and pressure, compute the
properties of water once (`iapws_eos_t <double> {}.compute_properties_tp (T,
P)`), then those of each species with them (`compute_properties (data, T, P,
water)`).

hkf computes everywhere and flags nothing: the limits of validity of the
models (e.g. SUPCRT92's, at low density) are for the client to apply (see
[doc/models.md](doc/models.md)).

## Dependencies
- A C++23 compiler. gcc 13 rejects the functions of `zhang_2005` that find
  the density (`density_pt (p, t)`).
- The [iapws][iapws] library, version 0.1, with its dependency, the
  [array][array] library, and the [root_finding][root_finding] library,
  version 0.1, with its dependency, the [automatic_differentiation][ad]
  library. With CMake, if they aren't installed, CMake downloads them.
- [CMake](https://cmake.org) 3.25 or later, to install the library or run the
  tests.
- To run the tests, the [doctest](https://github.com/doctest/doctest) library,
  version 2.5 or later, and the [finite_difference][fd] library, version 0.1.
  If they aren't installed, CMake downloads them.

## Installation
This is a header-only library. It can be used in any of these ways:
- copy the `include` directory where your compiler can find it, with those of
  its dependencies;
- from a CMake project, with `add_subdirectory` or `FetchContent`, then link to
  the `calculisto::hkf` target;
- install it with CMake:
  ```
  cmake --preset dev
  cmake --install build/dev --prefix <directory>
  ```
  then, from a CMake project:
  ```cmake
  find_package (calculisto_hkf 0.1 REQUIRED)
  target_link_libraries (<target> PRIVATE calculisto::hkf)
  ```
  adding `<directory>` to `CMAKE_PREFIX_PATH` if it isn't a standard location.
  If CMake downloaded iapws and root_finding, they are installed too, in the
  same directory.

## Tests
To configure, build and run the tests with the default compiler, execute
```
cmake --workflow --preset dev
```
in the root directory of the project. The tests are compiled with warnings as
errors, and run with the address sanitizer and, except with MSVC and clang-cl,
the undefined behavior sanitizer. They also check that the installed library
can be used with `find_package`. They compare hkf with values computed by
SUPCRT92, and with the papers of the models.

With clang-cl, the address sanitizer doesn't detect the use of the stack after
a return: its instrumentation crashes a function whose catch handler is left
by an exception ([llvm/llvm-project#215376][215376]).

Other presets select a compiler: `gcc`, `clang`, `clang-libcxx`, and on
Windows `msvc` and `clang-cl`. `cmake --list-presets=workflow` lists them.

## License
SPDX-License-Identifier: AGPL-3.0-or-later

## Affiliation
This material is developed by the Numerical Modelling platform at the
Institut des Sciences de la Terre d'Orléans (https://www.isto-orleans.fr),
a joint laboratory of the University of Orléans (https://www.univ-orleans.fr),
the french National Center For Scientific Research (https://www.cnrs.fr) and
the french Geological Survey (https://www.brgm.fr).

[![logo ISTO][isto-logo]][isto] &emsp;
[![logo CNRS][cnrs-logo]][cnrs] &emsp;
[![logo UO][uo-logo]][uo] &emsp;
[![logo BRGM][brgm-logo]][brgm]

[isto-logo]: https://calcul-isto.cnrs-orleans.fr/logos/isto-156.png
[isto]: https://www.isto-orleans.fr
[cnrs-logo]: https://calcul-isto.cnrs-orleans.fr/logos/cnrs-128.png
[cnrs]: https://www.cnrs.fr
[uo-logo]: https://calcul-isto.cnrs-orleans.fr/logos/uo-128.png
[uo]: https://www.univ-orleans.fr
[brgm-logo]: https://calcul-isto.cnrs-orleans.fr/logos/brgm-256.png
[brgm]: https://www.brgm.fr
[supcrt92]: https://doi.org/10.1016/0098-3004(92)90029-Q
[iapws]: https://github.com/calculisto/iapws
[array]: https://github.com/calculisto/array
[root_finding]: https://github.com/calculisto/root_finding
[ad]: https://github.com/calculisto/automatic_differentiation
[fd]: https://github.com/calculisto/finite_difference
[215376]: https://github.com/llvm/llvm-project/issues/215376
