PROJECT=hkf
LINK.o=${LINK.cc}

CXXFLAGS=-g \
					-std=c++26 -Wall -Wextra -Wconversion -Wshadow \
					-I../git_submodules/calculisto/auto_diff/include/ \
					-I../git_submodules/calculisto/array/include/ \
					-I../git_submodules/calculisto/iapws/include/ \
					-I../git_submodules/calculisto/root_finding/include/ \
					-I../git_submodules/calculisto/finite_difference/include/ \

LDLIBS+= -lfmt

