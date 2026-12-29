#include "LAMPSGeometryExport.hh"
#include "DetectorConstruction.hh"
#include "G4Box.hh"
#include "G4DisplacedSolid.hh"
#include "G4ExtrudedSolid.hh"
#include "G4IntersectionSolid.hh"
#include "G4MultiUnion.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Polyhedra.hh"
#include "G4Sphere.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Trd.hh"
#include "G4Tubs.hh"
#include "G4UnionSolid.hh"

#include <TFile.h>
#include <TGeoBBox.h>
#include <TGeoBoolNode.h>
#include <TGeoCompositeShape.h>
#include <TGeoManager.h>
#include <TGeoPgon.h>
#include <TGeoSphere.h>
#include <TGeoTrd2.h>
#include <TGeoTube.h>
#include <TGeoXtru.h>
#include <map>
#include <stdexcept>

namespace {
// Translate the actual placement tree, including Boolean operands in the TOF
// frames. TGeo owns the shapes, matrices, media and volumes after registration.
TGeoCombiTrans* Placement(const G4RotationMatrix& r, const G4ThreeVector& t)
{
    double a[] = {r.xx(),r.xy(),r.xz(), r.yx(),r.yy(),r.yz(), r.zx(),r.zy(),r.zz()};
    TGeoRotation rotation;
    rotation.SetMatrix(a);
    auto* matrix = new TGeoCombiTrans;
    matrix->SetRotation(rotation);
    matrix->SetTranslation(t.x()/cm,t.y()/cm,t.z()/cm);
    return matrix;
}

struct Operand {
    TGeoShape* shape;
    TGeoMatrix* transform = nullptr;
};

Operand Convert(const G4VSolid* solid);

// A balanced tree keeps navigation through large multi-unions shallow.
Operand Combine(const G4MultiUnion& parts, int first, int end)
{
    if (end <= first) throw std::runtime_error("Empty Geant4 multi-union");
    if (end-first==1) {
        auto item = Convert(parts.GetSolid(first));
        if (item.transform) throw std::runtime_error("Nested displaced multi-union operand");
        const auto& t = parts.GetTransformation(first);
        return {item.shape,Placement(t.getRotation(),t.getTranslation())};
    }
    const int mid = first+(end-first)/2;
    auto a = Combine(parts,first,mid), b = Combine(parts,mid,end);
    return {new TGeoCompositeShape(parts.GetName().c_str(),
        new TGeoUnion(a.shape,b.shape,a.transform,b.transform))};
}

Operand Convert(const G4VSolid* solid)
{
    const char* name = solid->GetName().c_str();
    if (auto* s = dynamic_cast<const G4Box*>(solid))
        return {new TGeoBBox(name,s->GetXHalfLength()/cm,s->GetYHalfLength()/cm,s->GetZHalfLength()/cm)};
    if (auto* s = dynamic_cast<const G4Tubs*>(solid)) {
        const double lo=s->GetInnerRadius()/cm, hi=s->GetOuterRadius()/cm, z=s->GetZHalfLength()/cm;
        if (s->GetDeltaPhiAngle()>=CLHEP::twopi) return {new TGeoTube(name,lo,hi,z)};
        return {new TGeoTubeSeg(name,lo,hi,z,s->GetStartPhiAngle()/deg,
                                (s->GetStartPhiAngle()+s->GetDeltaPhiAngle())/deg)};
    }
    if (auto* s = dynamic_cast<const G4Sphere*>(solid))
        return {new TGeoSphere(name,s->GetInnerRadius()/cm,s->GetOuterRadius()/cm,
            s->GetStartThetaAngle()/deg,(s->GetStartThetaAngle()+s->GetDeltaThetaAngle())/deg,
            s->GetStartPhiAngle()/deg,(s->GetStartPhiAngle()+s->GetDeltaPhiAngle())/deg)};
    if (auto* s = dynamic_cast<const G4Trd*>(solid))
        return {new TGeoTrd2(name,s->GetXHalfLength1()/cm,s->GetXHalfLength2()/cm,
                             s->GetYHalfLength1()/cm,s->GetYHalfLength2()/cm,s->GetZHalfLength()/cm)};
    if (auto* s = dynamic_cast<const G4Polyhedra*>(solid)) {
        const auto& p = *s->GetOriginalParameters();
        auto* shape = new TGeoPgon(name,p.Start_angle/deg,p.Opening_angle/deg,p.numSide,p.Num_z_planes);
        // Geant4 stores corner radii. TGeoPgon takes distances to the flats.
        const double scale = std::cos(.5*p.Opening_angle/p.numSide)/cm;
        for (int i=0; i<p.Num_z_planes; ++i)
            shape->DefineSection(i,p.Z_values[i]/cm,p.Rmin[i]*scale,p.Rmax[i]*scale);
        return {shape};
    }
    if (auto* s = dynamic_cast<const G4ExtrudedSolid*>(solid)) {
        auto* shape = new TGeoXtru(s->GetNofZSections());
        shape->SetName(name);
        std::vector<double> x,y;
        for (int i=0; i<s->GetNofVertices(); ++i) {
            const auto v = s->GetVertex(i);
            x.push_back(v.x()/cm);
            y.push_back(v.y()/cm);
        }
        if (!shape->DefinePolygon(x.size(),x.data(),y.data()))
            throw std::runtime_error("Invalid polygon "+solid->GetName());
        for (int i=0; i<s->GetNofZSections(); ++i) {
            const auto p=s->GetZSection(i);
            shape->DefineSection(i,p.fZ/cm,p.fOffset.x()/cm,p.fOffset.y()/cm,p.fScale);
        }
        return {shape};
    }
    if (auto* s = dynamic_cast<const G4DisplacedSolid*>(solid)) {
        auto inner = Convert(s->GetConstituentMovedSolid());
        if (inner.transform) throw std::runtime_error("Nested displaced solid");
        return {inner.shape, Placement(s->GetObjectRotation(),s->GetObjectTranslation())};
    }
    if (auto* s = dynamic_cast<const G4MultiUnion*>(solid))
        return Combine(*s,0,s->GetNumberOfSolids());
    if (auto* s = dynamic_cast<const G4BooleanSolid*>(solid)) {
        auto a=Convert(s->GetConstituentSolid(0)), b=Convert(s->GetConstituentSolid(1));
        TGeoBoolNode* op = nullptr;
        if (dynamic_cast<const G4UnionSolid*>(s))
            op = new TGeoUnion(a.shape,b.shape,a.transform,b.transform);
        if (dynamic_cast<const G4SubtractionSolid*>(s))
            op = new TGeoSubtraction(a.shape,b.shape,a.transform,b.transform);
        if (dynamic_cast<const G4IntersectionSolid*>(s))
            op = new TGeoIntersection(a.shape,b.shape,a.transform,b.transform);
        if (op) return {new TGeoCompositeShape(name,op)};
    }
    throw std::runtime_error("Unsupported Geant4 solid "+solid->GetEntityType());
}

struct DetectorTree {
    std::map<const G4Material*,TGeoMedium*> media;
    std::map<const G4LogicalVolume*,TGeoVolume*> volumes;

    TGeoMedium* Medium(const G4Material* material)
    {
        auto& medium = media[material];
        if (!medium) {
            const char* name = material->GetName().c_str();
            auto* mix = new TGeoMixture(name,material->GetNumberOfElements(),material->GetDensity()/(g/cm3));
            for (size_t i=0; i<material->GetNumberOfElements(); ++i) {
                auto* element = material->GetElement(i);
                mix->AddElement(element->GetA()/(g/mole),element->GetZ(),material->GetFractionVector()[i]);
            }
            // Negative arguments request explicit lengths instead of ROOT's estimates.
            mix->SetRadLen(-material->GetRadlen()/cm,-material->GetNuclearInterLength()/cm);
            medium = new TGeoMedium(name,media.size(),mix);
        }
        return medium;
    }

    TGeoVolume* Volume(const G4LogicalVolume* lv)
    {
        auto& result = volumes[lv];
        if (result) return result;
        const auto solid = Convert(lv->GetSolid());
        if (solid.transform) throw std::runtime_error("Displaced top-level shape "+lv->GetName());
        result = new TGeoVolume(lv->GetName().c_str(),solid.shape,Medium(lv->GetMaterial()));
        for (size_t i=0; i<lv->GetNoDaughters(); ++i) {
            const auto* pv = lv->GetDaughter(i);
            if (pv->IsReplicated()) throw std::runtime_error("Unsupported replica "+pv->GetName());
            result->AddNode(Volume(pv->GetLogicalVolume()),pv->GetCopyNo(),
                            Placement(pv->GetObjectRotationValue(),pv->GetObjectTranslation()));
        }
        return result;
    }
};
}

void ExportLAMPSGeometry(const std::filesystem::path& file)
{
    if (file.extension()!=".root" || std::filesystem::exists(file))
        throw std::invalid_argument("Choose a new .root geometry file: "+file.string());
    DetectorConstruction detector;
    auto* world = detector.Construct();
    TGeoManager geometry("LAMPS","LAMPSMC geometry in cm");
    DetectorTree tree;
    geometry.SetTopVolume(tree.Volume(world->GetLogicalVolume()));
    geometry.CloseGeometry();
    TFile out(file.string().c_str(),"CREATE");
    if (out.IsZombie() || geometry.Write()<=0 || out.TestBit(TFile::kWriteError))
        throw std::runtime_error("Cannot save geometry "+file.string());
    G4cout << "Exported " << tree.volumes.size() << " logical volumes and " << tree.media.size()
           << " materials to " << file.string() << G4endl;
}
