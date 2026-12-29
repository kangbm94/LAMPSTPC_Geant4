/// @file
/// @brief Shared main for the compiled Analyzer commands. CMake selects the command,
/// execution mode and input count for each executable built from this file.

#include "AnalyzerApp.hh"

namespace analyzer { void ANALYZER_ENTRY(const Run&); }

/// Delegate argument parsing, ROOT setup and command execution to analyzer::Main.
int main(int argc, char** argv)
{
    return analyzer::Main(argc,argv,ANALYZER_NAME,analyzer::Mode::ANALYZER_MODE,
                          MIN_INPUTS,MAX_INPUTS,analyzer::ANALYZER_ENTRY);
}
