#pragma once

/// One pad sample before clustering. Its event index matches the input branch index.
struct TPCHit {
    int sector, layer, row;
    double x, y, z; // mm
    double edep;    // eV
    int electrons = -1; // unavailable for single mode and unsmeared samples

    bool IsValid() const;
};
