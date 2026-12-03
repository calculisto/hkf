cmake_minimum_required (VERSION 3.25)

project (calculisto_hkf
    VERSION 0.0.0
    DESCRIPTION "The HKF model of the properties of aqueous species"
    LANGUAGES CXX
)

include (GNUInstallDirs)

# The library: header-only.
add_library (calculisto_hkf INTERFACE)
add_library (calculisto::hkf ALIAS calculisto_hkf)
set_target_properties (calculisto_hkf PROPERTIES
    EXPORT_NAME hkf
)
target_include_directories (calculisto_hkf INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features (calculisto_hkf INTERFACE cxx_std_23)

# iapws and root_finding: the installed ones if their versions are
# compatible, otherwise downloaded.
include (FetchContent)
FetchContent_Declare (calculisto_iapws
    GIT_REPOSITORY https://github.com/calculisto/iapws.git
    GIT_TAG        0.1.0
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.1
)
FetchContent_Declare (calculisto_root_finding
    GIT_REPOSITORY https://github.com/calculisto/root_finding.git
    GIT_TAG        0.1.0
    GIT_SHALLOW    TRUE
    FIND_PACKAGE_ARGS 0.1
)
FetchContent_MakeAvailable (calculisto_iapws calculisto_root_finding)
target_link_libraries (calculisto_hkf INTERFACE
    calculisto::iapws
    calculisto::root_finding
)

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
