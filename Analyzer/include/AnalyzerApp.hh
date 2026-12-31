#pragma once

#include <string>

namespace analyzer {
struct AnalyzerParameterManager;
/// Validated settings, input files and output path for one invocation of an Analyzer command.
struct Run {
    const AnalyzerParameterManager& params;
    std::string input, second, output;
    bool interactive;
    bool refit = false, propagate = false;
    // Displays retain their loaders through the ROOT event loop.
    mutable void (*onClose)() = nullptr;
    ~Run() { if (onClose) onClose(); }
};
/// Selects the command-line options and output format for a compiled program.
enum class Mode { Tracking, Display, RootFile, Figures };
void RegisterCallbacks();
using Function = void (*)(const Run&);
/// Parse options, load settings, prepare ROOT and invoke the selected command.
int Main(int argc, char** argv, const char* name, Mode mode, int minInputs, int maxInputs,
         Function process);
}
