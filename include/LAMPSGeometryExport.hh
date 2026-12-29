#pragma once
#include <filesystem>

// Construct the selected Geant4 detector and write a ROOT TGeo file, in cm.
void ExportLAMPSGeometry(const std::filesystem::path& file);
