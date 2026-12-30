/// Export the configured Geant4 detector as a ROOT TGeoManager for GenFit.
/// Run with root -l -b -q 'ExportLAMPSGeometry.C("my.root","param/mixed.conf")'.
#include <TError.h>
#include <TSystem.h>
#include <filesystem>
#include <string>

int ExportLAMPSGeometry(const char* output = "", const char* config = "")
{
    namespace fs = std::filesystem;
    const auto dir = fs::absolute(__FILE__).parent_path();
    const auto exe = fs::is_regular_file(dir / "LAMPSMC")
        ? dir / "LAMPSMC" : dir / "build/LAMPSMC";
    if (gSystem->AccessPathName(exe.c_str(), kExecutePermission)) {
        Error("ExportLAMPSGeometry", "Build LAMPSMC first. Cannot execute %s", exe.c_str());
        return 1;
    }

    const fs::path manifest = config && *config ? fs::path(config) : dir / "param/tpc-sampling.conf";
    fs::path file = output ? output : "";
    if (file.empty()) {
        const auto folder = dir / "param/Geometry";
        file = folder / "LAMPSGeometry.root";
        for (int i = 1; fs::exists(file); ++i)
            file = folder / ("LAMPSGeometry_" + std::to_string(i) + ".root");
    }

    // TSystem::Exec uses a shell. Quote each argument, including embedded apostrophes.
    auto quote = [](const fs::path& path) {
        std::string result = "'";
        for (char c : path.string()) {
            if (c == '\'') result += "'\\''";
            else result += c;
        }
        return result + "'";
    };
    const auto command = quote(exe) + " -c " + quote(manifest) + " --export-geometry " + quote(file);
    return gSystem->Exec(command.c_str()) == 0 ? 0 : 1;
}
