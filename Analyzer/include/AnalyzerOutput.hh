#pragma once

#include <filesystem>

namespace analyzer {
/// Output directory for plots and tables. Compiled commands set it per program,
/// while ROOT macros write to figs/ in the working directory.
inline std::filesystem::path figures = "figs";
}
