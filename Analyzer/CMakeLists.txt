cmake_minimum_required(VERSION 3.16)
project(LAMPSAnalyzer LANGUAGES CXX)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_CURRENT_BINARY_DIR)
    message(FATAL_ERROR "Configure from Analyzer with cmake -S . -B build")
endif()
find_package(ROOT 6 CONFIG REQUIRED COMPONENTS Core RIO Tree TreePlayer Hist Graf Gpad
             Gui Physics MathCore Minuit2)
find_package(Threads REQUIRED)
message(STATUS "Using ROOT ${ROOT_VERSION} from ${ROOT_DIR}")

# Use the same plain C++ configuration reader as LAMPSMC. No Geant4 link is needed.
add_library(AnalyzerCore STATIC
    ../src/LAMPSParameterManager.cc
    src/TPCAnalysisManager.cc src/TPCClusterStudy.cc src/TPCClusterRefit.cc
    src/TPCHelixTrack.cc src/TPCHitCluster.cc src/TPCHitClustering.cc
    src/TPCHitPropagator.cc src/TPCHoughTransform.cc src/TPCKalmanFilter.cc
    src/TPCOwnership.cc src/TPCPatternRecognition.cc src/TPCResolution.cc
    src/TPCSecondarySearch.cc src/TPCTrackFit.cc src/TPCTrackFollowing.cc
    src/TPCPerformance.cc src/TPCTOF.cc src/TPCPerformancePlots.cc src/TPCPIDScores.cc src/TPCPositionPlots.cc
    src/TPCDisplayHelix.cc src/TPCDisplaySelection.cc src/XiReconstruction.cc
    src/ClusterInput.cc src/ClusterCharge.cc src/TPCDiffusion.cc src/ClusterInspector.cc src/ClusterOverview.cc)
target_compile_features(AnalyzerCore PUBLIC cxx_std_17)
target_include_directories(AnalyzerCore PUBLIC include ../include)
target_link_libraries(AnalyzerCore PUBLIC ROOT::Core ROOT::RIO ROOT::Tree ROOT::TreePlayer
    ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Gui ROOT::Physics ROOT::MathCore ROOT::Minuit2
    Threads::Threads)

option(LAMPS_WITH_GENFIT "Build GenFit support for TPCTracking" ON)
if(LAMPS_WITH_GENFIT)
    add_subdirectory(../genfit/LAMPSGenfit LAMPSGenfit)
    target_sources(AnalyzerCore PRIVATE src/GenfitManager.cc)
    target_compile_definitions(AnalyzerCore PUBLIC LAMPS_HAS_GENFIT)
    target_link_libraries(AnalyzerCore PUBLIC LAMPSGenfit)
endif()

# Compile the display, TPC studies and Xi entry points once. The ROOT macros
# and native commands share the same implementations and event types.
add_library(AnalyzerPrograms STATIC src/AnalyzerApp.cc src/AnalyzerParameterManager.cc
            exe/LAMPSTracking.cc exe/LAMPSPerformanceStudy.cc exe/XiReconstruction.cc)
target_compile_definitions(AnalyzerPrograms PRIVATE ANALYZER_COMPILED)
target_link_libraries(AnalyzerPrograms PUBLIC AnalyzerCore)

function(add_analyzer name mode min_inputs max_inputs)
    add_executable(${name} exe/main.cc)
    target_link_libraries(${name} PRIVATE AnalyzerPrograms)
    target_compile_definitions(${name} PRIVATE ANALYZER_NAME="${name}" ANALYZER_ENTRY=${name}
        ANALYZER_MODE=${mode} MIN_INPUTS=${min_inputs} MAX_INPUTS=${max_inputs})
    # ROOT resolves the compiled canvas callbacks by name.
    set_target_properties(${name} PROPERTIES ENABLE_EXPORTS ON
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")
    foreach(config IN LISTS CMAKE_CONFIGURATION_TYPES)
        string(TOUPPER "${config}" config)
        set_target_properties(${name} PROPERTIES
            RUNTIME_OUTPUT_DIRECTORY_${config} "${CMAKE_CURRENT_SOURCE_DIR}/bin")
    endforeach()
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/out/${name}")
endfunction()

add_analyzer(TPCTracking                Tracking 1 1)
add_analyzer(EventDisplay               Display  1 2)
add_analyzer(TPCClusterDiagnostics      Display  1 1)
add_analyzer(TPCHitSmearingDiagnostics  Display  1 1)
add_analyzer(PadLookup                  Display  0 0)
target_sources(PadLookup PRIVATE exe/PadLookup.cc)
add_analyzer(TPCPerformance             RootFile 1 1)
add_analyzer(TPCPositionResolution      Figures  1 2)
add_analyzer(XiReconstruction           RootFile 1 1)
add_analyzer(XiEventDisplay             Display  1 2)
add_analyzer(XiReconstructionEfficiency Figures  1 1)

include(CTest)
if(BUILD_TESTING)
    if(LAMPS_WITH_GENFIT)
        add_executable(GenfitTest tests/GenfitTest.cc)
        target_link_libraries(GenfitTest PRIVATE AnalyzerCore)
        add_test(NAME GenfitIntegration COMMAND GenfitTest)
    endif()
    add_executable(AnalyzerTest tests/AnalyzerTest.cc)
    target_link_libraries(AnalyzerTest PRIVATE AnalyzerPrograms)
    set_target_properties(AnalyzerTest PROPERTIES ENABLE_EXPORTS ON)
    add_test(NAME AnalyzerSettingsAndCallbacks COMMAND AnalyzerTest
             "${CMAKE_CURRENT_SOURCE_DIR}/param/default.conf")
    add_test(NAME AnalyzerCLI COMMAND TPCTracking --check-config --workers 4 --set TRACKING.EnergyLossCorrection=off)
    set_tests_properties(AnalyzerCLI PROPERTIES PASS_REGULAR_EXPRESSION "workers=4 ")
    add_test(NAME TrackingBatchOnly COMMAND TPCTracking --interactive --check-config)
    set_tests_properties(TrackingBatchOnly PROPERTIES WILL_FAIL TRUE)
    add_test(NAME EventDisplayBuffer COMMAND EventDisplay --check-config --refit --set DISPLAY.EventDisplayBufferCount=3)
    set_tests_properties(EventDisplayBuffer PROPERTIES PASS_REGULAR_EXPRESSION "EventDisplayBufferCount=3")
    find_program(ROOT_EXECUTABLE NAMES root HINTS "${ROOT_BINDIR}")
    if(ROOT_EXECUTABLE)
        foreach(test IN ITEMS Tracking Kalman PositionResolution HitPropagation ClusterRefit DisplayHelix Performance Xi XiView)
            add_test(NAME ${test} COMMAND "${ROOT_EXECUTABLE}" -l -b -q
                    "${CMAKE_CURRENT_SOURCE_DIR}/tests/${test}Test.C")
        endforeach()
    endif()
endif()
