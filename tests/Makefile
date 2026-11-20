.PHONY: check clean

include ../config.mk

tests: \
	tests.o \
	test_aqueous_species.o \
	test_born.o \
	test_dielectric_constant_sverjensky_2014.o \
	test_dielectric_constant_johnson_norton_1991.o \
	test_dielectric_constant_uematsu_franck_1980.o \
	test_eos_h2o_iapws.o \
	test_eos_h2o_zhang_duan_2005.o \
	test_hkf.o \
	test_minerals.o \
	test_standard_properties.o \
	test_supcrt92.o \

check: tests
	./tests


test_aqueous_species.o:                     test_aqueous_species.cpp                      ../include/calculisto/hkf/hkf.hpp ../include/calculisto/hkf/database_supcrt92_prons.hpp
test_born.o:                                test_born.cpp                                 ../include/calculisto/hkf/born.hpp
test_dielectric_constant_sverjensky_2014.o: test_dielectric_constant_sverjensky_2014.cpp  ../include/calculisto/hkf/dielectric_constant_sverjensky_2014.hpp
test_dielectric_constant_johnson_norton_1991.o: test_dielectric_constant_johnson_norton_1991.cpp ../include/calculisto/hkf/dielectric_constant_johnson_norton_1991.hpp
test_dielectric_constant_uematsu_franck_1980.o: test_dielectric_constant_uematsu_franck_1980.cpp ../include/calculisto/hkf/dielectric_constant_uematsu_franck_1980.hpp
test_eos_h2o_iapws.o:                       test_eos_h2o_iapws.cpp                        ../include/calculisto/hkf/eos_h2o_iapws.hpp
test_eos_h2o_zhang_duan_2005.o:             test_eos_h2o_zhang_duan_2005.cpp              ../include/calculisto/hkf/eos_h2o_zhang_duan_2005.hpp
test_hkf.o:                                 test_hkf.cpp                                  ../include/calculisto/hkf/hkf.hpp ../include/calculisto/hkf/eos_h2o_iapws.hpp eos_h2o.hpp
test_minerals.o:                            test_minerals.cpp                             ../include/calculisto/hkf/hkf.hpp ../include/calculisto/hkf/database_supcrt92_prons.hpp
test_standard_properties.o:                 test_standard_properties.cpp                  ../include/calculisto/hkf/hkf.hpp ../include/calculisto/hkf/eos_h2o_iapws.hpp
test_supcrt92.o:                            test_supcrt92.cpp                             ../include/calculisto/hkf/supcrt92.hpp

clean:
	rm -fr *.o tests
