#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
#include "supcrt92_tools.hpp"
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <array>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>
    using namespace calculisto::thermodynamics::hkf;

// Standard molal properties of minerals against SUPCRT92 (version 1.1, with
// its database dprons92.dat), at 500 and 5000 bar, from 0 to 1000 °C: G and H
// in cal/mol, S in cal/mol/K, V in cm3/mol, as printed by SUPCRT92 for
// one-mineral "reactions".
//
// The minerals cover the cases of SUPCRT92's minspc: no phase transition,
// with temperatures beyond Tmax (aragonite: Tmax = 326.85 °C, cristobalite,
// alpha: 726.85 °C), where the heat capacity is still integrated; one, two
// and three phase transitions (albite, chalcocite and pyrrhotite, iron),
// with temperatures beyond Tmax (albite: 926.85 °C, chalcocite: 826.85 °C);
// transitions whose temperature depends on pressure (ferrosilite and
// enstatite, also between their transitions at P_r and at P: ferrosilite
// at 5000 bar and 200 °C, enstatite at 1000 °C); and quartz and coesite
// (SUPCRT92's quartz subroutine). SUPCRT92 doesn't give those of
// ferrosilite and enstatite at 5000 bar and 0 °C, beyond the range of its
// equation of state of water.

namespace
{
        struct
    reference_t
    {
            std::string_view
        name;
            double
          P // bar
        , T // °C
        , G // cal/mol
        , H // cal/mol
        , S // cal/mol/K
        , V // cm3/mol
        ;
    };
        auto const
    references = std::vector <reference_t>
    {
      { "ARAGONITE", 500, 0, -268757., -288598., 19.9, 34.1 }
    , { "ARAGONITE", 500, 100, -271069., -286581., 26.2, 34.1 }
    , { "ARAGONITE", 500, 200, -273960., -284324., 31.5, 34.1 }
    , { "ARAGONITE", 500, 300, -277349., -281899., 36.2, 34.1 }
    , { "ARAGONITE", 500, 400, -281175., -279334., 40.3, 34.1 }
    , { "ARAGONITE", 500, 500, -285392., -276645., 44.0, 34.1 }
    , { "ARAGONITE", 500, 600, -289966., -273838., 47.4, 34.1 }
    , { "ARAGONITE", 500, 700, -294867., -270919., 50.6, 34.1 }
    , { "ARAGONITE", 500, 800, -300075., -267891., 53.5, 34.1 }
    , { "ARAGONITE", 500, 900, -305571., -264754., 56.3, 34.1 }
    , { "ARAGONITE", 500, 1000, -311338., -261511., 59.0, 34.1 }
    , { "ARAGONITE", 5000, 0, -265084., -284924., 19.9, 34.1 }
    , { "ARAGONITE", 5000, 100, -267396., -282908., 26.2, 34.1 }
    , { "ARAGONITE", 5000, 200, -270287., -280651., 31.5, 34.1 }
    , { "ARAGONITE", 5000, 300, -273676., -278226., 36.2, 34.1 }
    , { "ARAGONITE", 5000, 400, -277502., -275661., 40.3, 34.1 }
    , { "ARAGONITE", 5000, 500, -281719., -272972., 44.0, 34.1 }
    , { "ARAGONITE", 5000, 600, -286292., -270165., 47.4, 34.1 }
    , { "ARAGONITE", 5000, 700, -291194., -267246., 50.6, 34.1 }
    , { "ARAGONITE", 5000, 800, -296402., -264218., 53.5, 34.1 }
    , { "ARAGONITE", 5000, 900, -301898., -261081., 56.3, 34.1 }
    , { "ARAGONITE", 5000, 1000, -307665., -257838., 59.0, 34.1 }
    , { "CRISTOBALITE,ALPHA", 500, 0, -203340., -216704., 9.5, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 100, -204465., -215572., 13.0, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 200, -205924., -214249., 16.1, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 300, -207676., -212816., 18.9, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 400, -209686., -211309., 21.3, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 500, -211925., -209743., 23.5, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 600, -214370., -208126., 25.4, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 700, -217004., -206465., 27.2, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 800, -219810., -204762., 28.9, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 900, -222777., -203019., 30.4, 25.7 }
    , { "CRISTOBALITE,ALPHA", 500, 1000, -225895., -201238., 31.9, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 0, -200571., -213936., 9.5, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 100, -201697., -212804., 13.0, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 200, -203155., -211480., 16.1, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 300, -204907., -210048., 18.9, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 400, -206917., -208541., 21.3, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 500, -209156., -206974., 23.5, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 600, -211602., -205358., 25.4, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 700, -214235., -203696., 27.2, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 800, -217042., -201993., 28.9, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 900, -220009., -200250., 30.4, 25.7 }
    , { "CRISTOBALITE,ALPHA", 5000, 1000, -223127., -198469., 31.9, 25.7 }
    , { "ALBITE", 500, 0, -883926., -939665., 45.4, 100.2 }
    , { "ALBITE", 500, 100, -889276., -934519., 61.3, 100.2 }
    , { "ALBITE", 500, 200, -896127., -928611., 75.3, 100.2 }
    , { "ALBITE", 500, 300, -904294., -922086., 87.8, 100.2 }
    , { "ALBITE", 500, 400, -913658., -914977., 99.3, 100.2 }
    , { "ALBITE", 500, 500, -924110., -907495., 109.6, 100.2 }
    , { "ALBITE", 500, 600, -935549., -899758., 119.0, 100.2 }
    , { "ALBITE", 500, 700, -947887., -891832., 127.6, 100.2 }
    , { "ALBITE", 500, 800, -961049., -883761., 135.5, 100.2 }
    , { "ALBITE", 500, 900, -974969., -875572., 142.8, 100.2 }
    , { "ALBITE", 500, 1000, -989593., -867285., 149.6, 100.2 }
    , { "ALBITE", 5000, 0, -873144., -928883., 45.4, 100.2 }
    , { "ALBITE", 5000, 100, -878493., -923736., 61.3, 100.2 }
    , { "ALBITE", 5000, 200, -885345., -917828., 75.3, 100.2 }
    , { "ALBITE", 5000, 300, -893512., -911304., 87.8, 100.2 }
    , { "ALBITE", 5000, 400, -902876., -904194., 99.3, 100.2 }
    , { "ALBITE", 5000, 500, -913328., -896713., 109.6, 100.2 }
    , { "ALBITE", 5000, 600, -924767., -888975., 119.0, 100.2 }
    , { "ALBITE", 5000, 700, -937105., -881049., 127.6, 100.2 }
    , { "ALBITE", 5000, 800, -950267., -872978., 135.5, 100.2 }
    , { "ALBITE", 5000, 900, -964187., -864789., 142.8, 100.2 }
    , { "ALBITE", 5000, 1000, -978810., -856502., 149.6, 100.2 }
    , { "CHALCOCITE", 500, 0, -19595., -19122., 27.3, 27.5 }
    , { "CHALCOCITE", 500, 100, -22629., -17251., 33.1, 27.5 }
    , { "CHALCOCITE", 500, 200, -26472., -13977., 41.2, 27.5 }
    , { "CHALCOCITE", 500, 300, -30818., -11683., 45.6, 27.5 }
    , { "CHALCOCITE", 500, 400, -35561., -9463., 49.2, 27.5 }
    , { "CHALCOCITE", 500, 500, -40649., -7085., 52.5, 27.5 }
    , { "CHALCOCITE", 500, 600, -46021., -5053., 54.9, 27.5 }
    , { "CHALCOCITE", 500, 700, -51626., -3021., 57.1, 27.5 }
    , { "CHALCOCITE", 500, 800, -57439., -989., 59.1, 27.5 }
    , { "CHALCOCITE", 500, 900, -63443., 1043., 60.9, 27.5 }
    , { "CHALCOCITE", 500, 1000, -69620., 3075., 62.6, 27.5 }
    , { "CHALCOCITE", 5000, 0, -16640., -16167., 27.3, 27.5 }
    , { "CHALCOCITE", 5000, 100, -19673., -14296., 33.1, 27.5 }
    , { "CHALCOCITE", 5000, 200, -23516., -11021., 41.2, 27.5 }
    , { "CHALCOCITE", 5000, 300, -27862., -8727., 45.6, 27.5 }
    , { "CHALCOCITE", 5000, 400, -32605., -6508., 49.2, 27.5 }
    , { "CHALCOCITE", 5000, 500, -37694., -4129., 52.5, 27.5 }
    , { "CHALCOCITE", 5000, 600, -43065., -2097., 54.9, 27.5 }
    , { "CHALCOCITE", 5000, 700, -48670., -65., 57.1, 27.5 }
    , { "CHALCOCITE", 5000, 800, -54484., 1967., 59.1, 27.5 }
    , { "CHALCOCITE", 5000, 900, -60487., 3999., 60.9, 27.5 }
    , { "CHALCOCITE", 5000, 1000, -66664., 6031., 62.6, 27.5 }
    , { "PYRRHOTITE", 500, 0, -23521., -24101., 13.3, 18.2 }
    , { "PYRRHOTITE", 500, 100, -25067., -22729., 17.6, 18.2 }
    , { "PYRRHOTITE", 500, 200, -27109., -20489., 22.9, 18.2 }
    , { "PYRRHOTITE", 500, 300, -29570., -18749., 26.2, 18.2 }
    , { "PYRRHOTITE", 500, 400, -32335., -17167., 28.8, 18.2 }
    , { "PYRRHOTITE", 500, 500, -35312., -15774., 30.7, 18.2 }
    , { "PYRRHOTITE", 500, 600, -38472., -14359., 32.4, 18.2 }
    , { "PYRRHOTITE", 500, 700, -41795., -12919., 34.0, 18.2 }
    , { "PYRRHOTITE", 500, 800, -45268., -11455., 35.4, 18.2 }
    , { "PYRRHOTITE", 500, 900, -48878., -9968., 36.8, 18.2 }
    , { "PYRRHOTITE", 500, 1000, -52616., -8457., 38.0, 18.2 }
    , { "PYRRHOTITE", 5000, 0, -21563., -22144., 13.3, 18.2 }
    , { "PYRRHOTITE", 5000, 100, -23110., -20772., 17.6, 18.2 }
    , { "PYRRHOTITE", 5000, 200, -25151., -18532., 22.9, 18.2 }
    , { "PYRRHOTITE", 5000, 300, -27612., -16792., 26.2, 18.2 }
    , { "PYRRHOTITE", 5000, 400, -30377., -15209., 28.8, 18.2 }
    , { "PYRRHOTITE", 5000, 500, -33355., -13817., 30.7, 18.2 }
    , { "PYRRHOTITE", 5000, 600, -36514., -12401., 32.4, 18.2 }
    , { "PYRRHOTITE", 5000, 700, -39837., -10961., 34.0, 18.2 }
    , { "PYRRHOTITE", 5000, 800, -43310., -9498., 35.4, 18.2 }
    , { "PYRRHOTITE", 5000, 900, -46920., -8010., 36.8, 18.2 }
    , { "PYRRHOTITE", 5000, 1000, -50659., -6499., 38.0, 18.2 }
    , { "IRON", 500, 0, 241., -64., 6.0, 7.1 }
    , { "IRON", 500, 100, -457., 544., 7.9, 7.1 }
    , { "IRON", 500, 200, -1327., 1203., 9.5, 7.1 }
    , { "IRON", 500, 300, -2342., 1925., 10.8, 7.1 }
    , { "IRON", 500, 400, -3490., 2717., 12.1, 7.1 }
    , { "IRON", 500, 500, -4762., 3581., 13.3, 7.1 }
    , { "IRON", 500, 600, -6149., 4518., 14.4, 7.1 }
    , { "IRON", 500, 700, -7649., 5528., 15.5, 7.1 }
    , { "IRON", 500, 800, -9269., 6942., 16.9, 7.1 }
    , { "IRON", 500, 900, -11011., 8055., 17.9, 7.1 }
    , { "IRON", 500, 1000, -12854., 9122., 18.8, 7.1 }
    , { "IRON", 5000, 0, 1004., 699., 6.0, 7.1 }
    , { "IRON", 5000, 100, 305., 1307., 7.9, 7.1 }
    , { "IRON", 5000, 200, -564., 1965., 9.5, 7.1 }
    , { "IRON", 5000, 300, -1580., 2688., 10.8, 7.1 }
    , { "IRON", 5000, 400, -2728., 3480., 12.1, 7.1 }
    , { "IRON", 5000, 500, -3999., 4344., 13.3, 7.1 }
    , { "IRON", 5000, 600, -5387., 5280., 14.4, 7.1 }
    , { "IRON", 5000, 700, -6886., 6291., 15.5, 7.1 }
    , { "IRON", 5000, 800, -8506., 7705., 16.9, 7.1 }
    , { "IRON", 5000, 900, -10248., 8818., 17.9, 7.1 }
    , { "IRON", 5000, 1000, -12092., 9884., 18.8, 7.1 }
    , { "FERROSILITE", 500, 0, -266677., -285793., 19.8, 33.0 }
    , { "FERROSILITE", 500, 100, -269016., -283525., 26.8, 33.0 }
    , { "FERROSILITE", 500, 200, -272011., -280971., 32.9, 33.0 }
    , { "FERROSILITE", 500, 300, -275561., -278298., 38.0, 33.0 }
    , { "FERROSILITE", 500, 400, -279591., -275486., 42.5, 33.0 }
    , { "FERROSILITE", 500, 500, -284050., -272555., 46.6, 33.0 }
    , { "FERROSILITE", 500, 600, -288895., -269516., 50.3, 33.0 }
    , { "FERROSILITE", 500, 700, -294095., -266374., 53.7, 33.0 }
    , { "FERROSILITE", 500, 800, -299624., -263134., 56.9, 33.0 }
    , { "FERROSILITE", 500, 900, -305459., -259799., 59.8, 33.0 }
    , { "FERROSILITE", 500, 1000, -311583., -256370., 62.6, 33.0 }
    , { "FERROSILITE", 5000, 100, -265471., -279981., 26.8, 33.0 }
    , { "FERROSILITE", 5000, 200, -268456., -277459., 32.8, 33.0 }
    , { "FERROSILITE", 5000, 300, -272011., -274748., 38.0, 33.0 }
    , { "FERROSILITE", 5000, 400, -276041., -271936., 42.5, 33.0 }
    , { "FERROSILITE", 5000, 500, -280500., -269005., 46.6, 33.0 }
    , { "FERROSILITE", 5000, 600, -285345., -265965., 50.3, 33.0 }
    , { "FERROSILITE", 5000, 700, -290545., -262824., 53.7, 33.0 }
    , { "FERROSILITE", 5000, 800, -296074., -259584., 56.9, 33.0 }
    , { "FERROSILITE", 5000, 900, -301909., -256249., 59.8, 33.0 }
    , { "FERROSILITE", 5000, 1000, -308032., -252820., 62.6, 33.0 }
    , { "ENSTATITE", 500, 0, -348172., -369768., 14.6, 31.3 }
    , { "ENSTATITE", 500, 100, -349946., -367776., 20.8, 31.3 }
    , { "ENSTATITE", 500, 200, -352304., -365476., 26.2, 31.3 }
    , { "ENSTATITE", 500, 300, -355170., -363004., 31.0, 31.3 }
    , { "ENSTATITE", 500, 400, -358479., -360417., 35.1, 31.3 }
    , { "ENSTATITE", 500, 500, -362181., -357740., 38.8, 31.3 }
    , { "ENSTATITE", 500, 600, -366235., -354988., 42.2, 31.3 }
    , { "ENSTATITE", 500, 700, -370622., -351969., 45.5, 31.3 }
    , { "ENSTATITE", 500, 800, -375311., -349092., 48.3, 31.3 }
    , { "ENSTATITE", 500, 900, -380269., -346216., 50.8, 31.3 }
    , { "ENSTATITE", 500, 1000, -385467., -343327., 53.2, 31.3 }
    , { "ENSTATITE", 5000, 100, -346582., -364412., 20.8, 31.3 }
    , { "ENSTATITE", 5000, 200, -348940., -362112., 26.2, 31.3 }
    , { "ENSTATITE", 5000, 300, -351806., -359641., 31.0, 31.3 }
    , { "ENSTATITE", 5000, 400, -355115., -357053., 35.1, 31.3 }
    , { "ENSTATITE", 5000, 500, -358817., -354376., 38.8, 31.3 }
    , { "ENSTATITE", 5000, 600, -362871., -351624., 42.2, 31.3 }
    , { "ENSTATITE", 5000, 700, -367256., -348603., 45.5, 31.3 }
    , { "ENSTATITE", 5000, 800, -371945., -345726., 48.3, 31.3 }
    , { "ENSTATITE", 5000, 900, -376903., -342850., 50.8, 31.3 }
    , { "ENSTATITE", 5000, 1000, -382101., -339961., 53.2, 31.3 }
    , { "QUARTZ", 500, 0, -204140., -217640., 9.0, 22.6 }
    , { "QUARTZ", 500, 100, -205214., -216518., 12.4, 22.8 }
    , { "QUARTZ", 500, 200, -206617., -215202., 15.6, 22.9 }
    , { "QUARTZ", 500, 300, -208316., -213750., 18.3, 23.0 }
    , { "QUARTZ", 500, 400, -210278., -212187., 20.9, 23.1 }
    , { "QUARTZ", 500, 500, -212480., -210524., 23.2, 23.2 }
    , { "QUARTZ", 500, 600, -214908., -208507., 25.6, 23.7 }
    , { "QUARTZ", 500, 700, -217557., -206887., 27.4, 23.7 }
    , { "QUARTZ", 500, 800, -220374., -205247., 29.0, 23.7 }
    , { "QUARTZ", 500, 900, -223344., -203588., 30.4, 23.7 }
    , { "QUARTZ", 500, 1000, -226457., -201910., 31.8, 23.7 }
    , { "QUARTZ", 5000, 0, -201718., -215256., 8.8, 22.4 }
    , { "QUARTZ", 5000, 100, -202778., -214133., 12.3, 22.5 }
    , { "QUARTZ", 5000, 200, -204168., -212817., 15.4, 22.7 }
    , { "QUARTZ", 5000, 300, -205852., -211366., 18.2, 22.8 }
    , { "QUARTZ", 5000, 400, -207800., -209803., 20.7, 22.9 }
    , { "QUARTZ", 5000, 500, -209989., -208140., 23.0, 23.1 }
    , { "QUARTZ", 5000, 600, -212390., -206695., 24.8, 23.2 }
    , { "QUARTZ", 5000, 700, -214964., -204965., 26.7, 23.3 }
    , { "QUARTZ", 5000, 800, -217822., -202696., 29.0, 23.7 }
    , { "QUARTZ", 5000, 900, -220793., -201037., 30.4, 23.7 }
    , { "QUARTZ", 5000, 1000, -223906., -199359., 31.8, 23.7 }
    , { "COESITE", 500, 0, -203065., -216623., 8.8, 20.6 }
    , { "COESITE", 500, 100, -204114., -215523., 12.2, 20.7 }
    , { "COESITE", 500, 200, -205487., -214229., 15.2, 20.8 }
    , { "COESITE", 500, 300, -207150., -212799., 18.0, 21.0 }
    , { "COESITE", 500, 400, -209073., -211258., 20.4, 21.1 }
    , { "COESITE", 500, 500, -211233., -209617., 22.7, 21.2 }
    , { "COESITE", 500, 600, -213606., -207912., 24.8, 21.7 }
    , { "COESITE", 500, 700, -216173., -206314., 26.5, 21.7 }
    , { "COESITE", 500, 800, -218906., -204696., 28.1, 21.7 }
    , { "COESITE", 500, 900, -221790., -203059., 29.6, 21.7 }
    , { "COESITE", 500, 1000, -224815., -201403., 30.9, 21.7 }
    , { "COESITE", 5000, 0, -200863., -214459., 8.6, 20.4 }
    , { "COESITE", 5000, 100, -201898., -213359., 12.0, 20.5 }
    , { "COESITE", 5000, 200, -203258., -212064., 15.1, 20.6 }
    , { "COESITE", 5000, 300, -204907., -210635., 17.8, 20.8 }
    , { "COESITE", 5000, 400, -206816., -209094., 20.3, 20.9 }
    , { "COESITE", 5000, 500, -208962., -207453., 22.6, 21.0 }
    , { "COESITE", 5000, 600, -211318., -206030., 24.3, 21.2 }
    , { "COESITE", 5000, 700, -213844., -204322., 26.2, 21.3 }
    , { "COESITE", 5000, 800, -216575., -202365., 28.1, 21.7 }
    , { "COESITE", 5000, 900, -219459., -200728., 29.6, 21.7 }
    , { "COESITE", 5000, 1000, -222484., -199072., 30.9, 21.7 }
    };
} // namespace

// The entropies of the alpha-beta transition of quartz (cal/mol/K): hkf's,
// from the Clapeyron relation of its volumes and slope, and SUPCRT92's.
    constexpr auto
hkf_quartz_transition_entropy = 38.5 * (0.2372e2 - 0.23348e2)
    / bar_cm3_per_calorie;
    constexpr auto
supcrt92_quartz_transition_entropy = 0.342;

// To SUPCRT92's digits: within half a unit of its last digit, plus, for G,
// H and S, the excess of its volume integral (see supcrt92_tools.hpp).
// Where quartz is between its transitions (also for coesite), SUPCRT92
// subtracts its entropy of transition from S, and T times it from H,
// outside its volume integral; and that entropy differs from hkf's.
TEST_CASE("minerals: SUPCRT92")
{
        using calculisto::thermodynamics::hkf::tests::in_supcrt92_units;
        using calculisto::thermodynamics::hkf::tests::printed_half_unit;
        using
    calculisto::thermodynamics::hkf::tests::supcrt92_volume_integral_excess;
        using
    calculisto::thermodynamics::hkf::tests::quartz_between_its_transitions;
        using std::abs;
    for (auto const& r: references)
    {
        CAPTURE(r.name);
        CAPTURE(r.P);
        CAPTURE(r.T);
            auto const&
        data = database::supcrt92_prons.get_mineral (r.name);
            auto const
        T = r.T + 273.15;
            auto const
        value = in_supcrt92_units (compute_properties (data, T, r.P * 1e5));
            auto const
        at_P_r = in_supcrt92_units (
              compute_properties (data, T, standard_pressure)
        );
            auto const
        transition =
                (r.name == "QUARTZ" or r.name == "COESITE")
            and quartz_between_its_transitions (T, r.P)
        ;
            auto const
        transition_entropy = transition ? hkf_quartz_transition_entropy : 0.;
            auto const
        transition_entropy_difference = transition
            ? hkf_quartz_transition_entropy - supcrt92_quartz_transition_entropy
            : 0.;
            auto const
        volume_integral = std::array {
              value[0] - at_P_r[0]
            , value[1] - at_P_r[1] + T * transition_entropy
            , value[2] - at_P_r[2] + transition_entropy
        };
            auto const
        difference_from_supcrt92 = std::array {
              0.
            , T * transition_entropy_difference
            , transition_entropy_difference
            , 0.
        };
            auto const
        reference = std::array { r.G, r.H, r.S, r.V };
        for (auto i = 0uz; i < reference.size (); ++i)
        {
            CAPTURE(i);
                auto const
            excess = i < 3
                ? supcrt92_volume_integral_excess * abs (volume_integral[i])
                : 0.;
                auto const
            tolerance = printed_half_unit[i]
                + excess
                + abs (difference_from_supcrt92[i]);
            CHECK(within_relative (value[i], reference[i], 0., tolerance));
        }
    }
}

// The derivatives of the properties of every mineral of the database: V =
// dG/dP, S = -dG/dT, Cp = dH/dT. Away from their phase transitions (by 1 K),
// at P_r and at P, where the properties have kinks.
//
// Between a transition crossed at P_r and the same at P, where the phase
// at P is that of lower temperature (ferrosilite at 5000 bar and 200 C,
// enstatite at 1000 C), the volume integral crosses the transition at
// P_t = P_r + dP/dT (T - T_t), which depends on T, and the entropy lacks
// its derivative: S - (-dG/dT) and dH/dT - Cp are DV_t dP/dT (0.375 and
// 1.297 J/mol/K), in SUPCRT92's code (pttrms) as in Johnson et al. (1992,
// eqs. 78 and 80), whose sums of the enthalpies of transition differ (see
// compute_properties). To be decided: until then, the check is that of this
// difference. Quartz, which SUPCRT92 computes apart with that derivative,
// is checked across it.
TEST_CASE("minerals: derivatives")
{
        using calculisto::finite_difference::check_derivative;
        using
    properties_t = molal_properties_t <double>;
    for (auto const& raw_data: database::supcrt92_prons_data::minerals)
    for (auto const P_in_bar: { 1., 500., 2000., 5000. })
    for (auto const T_in_C: { 25., 200., 400., 600., 800., 1000. })
    {
        // The data as the database gives them, with its invalid values
        // replaced.
            auto const
        data = database::supcrt92_prons.get_mineral (raw_data.name);
        CAPTURE(data.name);
        CAPTURE(P_in_bar);
        CAPTURE(T_in_C);
            auto const
        T = T_in_C + 273.15;
            auto
        near_a_transition = false;
        // DV_t dP/dT (J/mol/K) of the transitions between P_r and P.
            auto
        missing_entropy = 0.;
        for (auto i = 0uz; i < data.max_phase_transition_count; ++i)
        {
                auto const
            T_transition_at_P = data.dP_dT[i] == 0
                ? data.T[i]
                : data.T[i]
                    + (P_in_bar - standard_pressure * bar_per_pascal)
                    / data.dP_dT[i];
            near_a_transition =
                   near_a_transition
                or std::fabs (T - data.T[i]) < 1
                or std::fabs (T - T_transition_at_P) < 1
            ;
            if (
                    T > data.T[i]
                and T < T_transition_at_P
                and data.name != "QUARTZ"
            ){
                missing_entropy += data.DVt[i] * data.dP_dT[i] * 0.1;
            }
        }
        if (near_a_transition)
        {
            continue;
        }
            auto const
        property = [&] (auto member, double sign = 1, double offset = 0)
        {
            return [&data, member, sign, offset] (double T_, double P_)
            {
                return sign * compute_properties (data, T_, P_).*member
                    + offset;
            };
        };
            auto const
        P = P_in_bar * 1e5;
        CHECK(check_derivative <1> (
              property (&properties_t::gibbs_energy)
            , property (&properties_t::volume)
            , T
            , P
        ));
        CHECK(check_derivative <0> (
              property (&properties_t::gibbs_energy)
            , property (&properties_t::entropy, -1, missing_entropy)
            , T
            , P
        ));
        CHECK(check_derivative <0> (
              property (&properties_t::enthalpy)
            , property (
                  &properties_t::isobaric_heat_capacity
                , 1
                , missing_entropy
              )
            , T
            , P
        ));
    }
}

TEST_CASE("aqueous species without equation-of-state parameters")
{
    // SUPCRT92 marks the missing a1-a4 of HNO3,aq with 999, scaled like the
    // parameters; they are set to 0, as SUPCRT92 does.
        auto const
    d = database::supcrt92_prons.get_aqueous_species ("HNO3,aq");
    CHECK(d.a_1 == 0);
    CHECK(d.a_2 == 0);
    CHECK(d.a_3 == 0);
    CHECK(d.a_4 == 0);
    // Other species keep their parameters.
    CHECK(database::supcrt92_prons.get_aqueous_species ("Ca+2").a_3 != 0);
}

// Quartz between its transitions at P_r and at P, where it is beta at P_r
// and alpha at P: there SUPCRT92's heat capacity is that at P_r rather than
// dH/dT, and its entropy of transition (0.342) isn't that of the Clapeyron
// relation (0.3423), so that S isn't -dG/dT (see compute_properties). Also
// on both sides of the band.
TEST_CASE("quartz: derivatives across its alpha-beta transition")
{
        using calculisto::finite_difference::check_derivative;
        auto const
    quartz = database::supcrt92_prons.get_mineral ("QUARTZ");
        auto const
    property = [&] (auto member, double sign = 1)
    {
        return [&quartz, member, sign] (double T, double P)
        {
            return sign * compute_properties (quartz, T, P).*member;
        };
    };
        using
    properties_t = molal_properties_t <double>;
    for (auto const P_in_bar: { 1000., 2000., 3500., 5000. })
    for (auto const T_in_C: { 560., 580., 600., 650., 700., 720. })
    {
        CAPTURE(P_in_bar);
        CAPTURE(T_in_C);
            auto const
        T = T_in_C + 273.15;
            auto const
        P = P_in_bar * 1e5;
        CHECK(check_derivative <0> (
              property (&properties_t::gibbs_energy)
            , property (&properties_t::entropy, -1)
            , T
            , P
        ));
        CHECK(check_derivative <0> (
              property (&properties_t::enthalpy)
            , property (&properties_t::isobaric_heat_capacity)
            , T
            , P
        ));
    }
}
