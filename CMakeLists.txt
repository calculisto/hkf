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

# Installation, for use with find_package (calculisto_hkf): by default only
# when this is the main project, not when it is used by another one
# (add_subdirectory, FetchContent).
option (CALCULISTO_HKF_INSTALL
    "Generate the installation rules"
    ${PROJECT_IS_TOP_LEVEL}
)

# iapws and root_finding: the installed ones if their versions are
# compatible, otherwise downloaded, and then installed with hkf, which needs
# them.
set (CALCULISTO_IAPWS_INSTALL ${CALCULISTO_HKF_INSTALL})
set (CALCULISTO_ROOT_FINDING_INSTALL ${CALCULISTO_HKF_INSTALL})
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

if (CALCULISTO_HKF_INSTALL)
    include (CMakePackageConfigHelpers)
    # Header-only, so independent of the architecture: under share/.
    set (config_directory "${CMAKE_INSTALL_DATADIR}/cmake/calculisto_hkf")
    install (TARGETS calculisto_hkf EXPORT calculisto_hkf_targets)
    install (DIRECTORY include/ DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install (EXPORT calculisto_hkf_targets
        NAMESPACE calculisto::
        FILE calculisto_hkfTargets.cmake
        DESTINATION "${config_directory}"
    )
    configure_package_config_file (
        cmake/calculisto_hkfConfig.cmake.in
        "${PROJECT_BINARY_DIR}/calculisto_hkfConfig.cmake"
        INSTALL_DESTINATION "${config_directory}"
    )
    # Version 0.x: a new minor version may break the API.
    write_basic_package_version_file (
        "${PROJECT_BINARY_DIR}/calculisto_hkfConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT
    )
    install (FILES
        "${PROJECT_BINARY_DIR}/calculisto_hkfConfig.cmake"
        "${PROJECT_BINARY_DIR}/calculisto_hkfConfigVersion.cmake"
        DESTINATION "${config_directory}"
    )
endif ()

# The tests, only when this is the main project.
if (PROJECT_IS_TOP_LEVEL)
    include (CTest)
    if (BUILD_TESTING)
        add_subdirectory (tests)
    endif ()
endif ()
