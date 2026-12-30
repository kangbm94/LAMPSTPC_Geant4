cmake_minimum_required(VERSION 3.16)
project(LAMPSMC LANGUAGES CXX)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_CURRENT_BINARY_DIR)
  message(FATAL_ERROR "Use a separate build directory: cmake -S . -B build")
endif()

find_package(Geant4 11.5 CONFIG REQUIRED COMPONENTS ui_all vis_all)
find_package(ROOT 6 CONFIG REQUIRED COMPONENTS Core RIO Tree Hist Geom)
message(STATUS "Using Geant4 ${Geant4_VERSION} from ${Geant4_DIR}")

file(GLOB sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cc")
add_executable(LAMPSMC LAMPSMC.cc ${sources})
target_compile_features(LAMPSMC PRIVATE cxx_std_17)
target_include_directories(LAMPSMC PRIVATE include)
target_link_libraries(LAMPSMC PRIVATE ${Geant4_LIBRARIES} ROOT::Core ROOT::RIO ROOT::Tree ROOT::Hist ROOT::Geom)

# Keep dataset version names from the linked toolkit, without installation paths.
set(dataset_entries "")
foreach(dataset IN LISTS Geant4_DATASETS)
  get_filename_component(folder "${Geant4_DATASET_${dataset}_PATH}" NAME)
  string(APPEND dataset_entries "  {\"${Geant4_DATASET_${dataset}_ENVVAR}\", \"${dataset}\", \"${folder}\"},\n")
endforeach()
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/LAMPSGeant4Datasets.hh" CONTENT
"#pragma once
inline constexpr struct { const char* variable; const char* name; const char* folder; }
    lampsGeant4Datasets[] = {
${dataset_entries}};
")
target_include_directories(LAMPSMC PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

foreach(script IN ITEMS run.mac vis.mac gui.mac ExportLAMPSGeometry.C)
  configure_file("${script}" "${script}" COPYONLY)
endforeach()

# Use the source directories directly, including for out-of-tree builds.
foreach(directory IN ITEMS param Analyzer)
  set(link_path "${CMAKE_CURRENT_BINARY_DIR}/${directory}")
  file(RELATIVE_PATH link_target "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/${directory}")
  if(IS_SYMLINK "${link_path}")
    file(READ_SYMLINK "${link_path}" current_target)
    if(current_target STREQUAL link_target)
      continue()
    endif()
    file(REMOVE "${link_path}")
  elseif(EXISTS "${link_path}")
    message(FATAL_ERROR "Move ${link_path} aside before configuring. LAMPSMC needs to create a symlink here.")
  endif()
  file(CREATE_LINK "${link_target}" "${link_path}" SYMBOLIC)
endforeach()
