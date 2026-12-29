# Build the downloaded GenFit library, without its examples and test suite.
set(BUILD_TESTING OFF)
set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
set(CMAKE_FIND_PACKAGE_PREFER_CONFIG ON)
find_package(Eigen3 CONFIG REQUIRED)
get_target_property(EIGEN3_INCLUDE_DIR Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
find_package(ROOT CONFIG REQUIRED COMPONENTS Geom Eve)
add_subdirectory(.. genfit2 EXCLUDE_FROM_ALL)
# ROOT searches for dictionary PCMs beside the loaded shared library.
set_target_properties(genfit2 PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "$<1:${CMAKE_CURRENT_BINARY_DIR}/genfit2>")

add_library(LAMPSGenfit STATIC src/LAMPSGenfitTrack.cc src/LAMPSGenfitHit.cc)
target_compile_features(LAMPSGenfit PUBLIC cxx_std_17)
target_include_directories(LAMPSGenfit PUBLIC include)
foreach(module core fields fitters measurements trackReps finitePlanes)
    target_include_directories(LAMPSGenfit SYSTEM PUBLIC ../${module}/include)
endforeach()
target_link_libraries(LAMPSGenfit PUBLIC genfit2 ROOT::Physics ROOT::Geom)
