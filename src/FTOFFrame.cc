#include "FTOFFrame.hh"
#include "TOFFrameUnion.hh"

#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Box.hh"
#include "G4ExtrudedSolid.hh"
#include "G4IntersectionSolid.hh"
#include "G4SubtractionSolid.hh"
#include "G4Tubs.hh"
#include "G4PhysicalConstants.hh"
#include "G4TwoVector.hh"
#include <cmath>
#include <vector>

#include "G4Colour.hh"
#include "G4VisAttributes.hh"

// LAMPS FToF frame from the six ACIS models dated 0110/0117.
namespace FTOFFrame {
namespace {
// XY cylinders and tabs are extended past both faces by different
// amounts. Trim once at the end to avoid coplanar Boolean unions.
G4VSolid* trim(TOFFrameUnion& raw,const G4String& name) {
  auto* stock = raw.Finish(true);
  auto* slab=new G4Box(name+"_Slab",700.*mm,700.*mm,10.*mm);
  return new G4IntersectionSolid(name,stock,slab);
}
G4Transform3D at(double angle,double r,double t=0.,double z=0.) {
  return G4RotateZ3D(angle*deg)*G4Translate3D(r*mm,t*mm,z*mm);
}
G4VSolid* inner(const G4String& name,double ri,double ro,double seat) {
  TOFFrameUnion raw(name+"_Stock");
  auto* band=new G4Tubs(name+"_Band",ri*mm,ro*mm,11.*mm,0.,CLHEP::twopi);
  raw.AddNode(*band,G4Transform3D());
  // Each tab is 40 wide. A 16 x 16 radial socket receives the rail.
  const double root=ro-5., tip=seat+16.;
  const std::vector<G4TwoVector> p={
    {root*mm,-20.*mm},{tip*mm,-20.*mm},{tip*mm,-8.*mm},
    {seat*mm,-8.*mm},{seat*mm,8.*mm},{tip*mm,8.*mm},
    {tip*mm,20.*mm},{root*mm,20.*mm}
  };
  auto* tab=new G4ExtrudedSolid(name+"_Tab",p,12.*mm,G4TwoVector(),1.,G4TwoVector(),1.);
  for(double phi:phiDeg) raw.AddNode(*tab,G4RotateZ3D(phi*deg));
  return trim(raw,name);
}
} // namespace

// File FTOF_InnerRing.dwg. Both inner-ring builders return centered solids.
G4VSolid* MakeInnerRing(const G4String& name) {
  return inner(name,209.4,224.4,236.4);
}
// File FTOF_InnerRing_2.dwg.
G4VSolid* MakeInnerRing2(const G4String& name) {
  return inner(name,135.,150.,169.5);
}

// One solid for all outer sectors. Six Common sectors and the Center
// form the continuous 307.5 degree arc. Rail is recessed by 50 mm.
G4VSolid* MakeOuterRing(const G4String& name) {
  TOFFrameUnion raw(name+"_Stock");
  auto* main=new G4Tubs(name+"_Main",654.*mm,669.*mm,11.*mm,
                         296.25*deg,307.5*deg);
  auto* rail=new G4Tubs(name+"_Rail",604.*mm,619.*mm,11.*mm,
                         243.75*deg,52.5*deg);
  raw.AddNode(*main,G4Transform3D());
  raw.AddNode(*rail,G4Transform3D());

  // Two 10 mm cheeks flank each ladder. At the two transitions the
  // cheeks on opposite sides belong to bands of different radii.
  auto* cheek=new G4Box(name+"_Cheek",18.*mm,5.*mm,12.*mm);
  TOFFrameUnion slots(name+"_Seats");
  // Slot reaches from the -Z face up to +2, leaving an 8 mm back.
  auto* cutter=new G4Box(name+"_Cut",62.*mm,8.*mm,7.*mm);
  for(unsigned i=0;i<phiDeg.size();++i) {
    double phi=phiDeg[i];
    for(int side:{-1,1}) {
      const bool bottom=(i==0 && side<0) || (i==7 && side>0);
      const double inner=bottom ? 604. : 654.;
      const double edge=std::sqrt(inner*inner-8.*8.)-30.;
      raw.AddNode(*cheek,at(phi,edge+18.,13.*side));
    }
    slots.AddNode(*cutter,at(phi,622.,0.,-5.));
  }
  auto* plate=trim(raw,name+"_Plate");
  return new G4SubtractionSolid(name,plate,slots.Finish());
}

// One ladder includes BOTH rails and BOTH rungs. The local drawing
// coordinates (u,v,w) are radius, axial Z, transverse width. The pivot
// is the frame center. Use LadderTransform(i) without radial translation.
G4VSolid* MakeLadder(const G4String& name) {
  // Outer silhouette of the assembled rails in the radial/axial plane.
  // The two rails occupy Z=[-151,-141] and [-10,2] respectively.
  const std::vector<G4TwoVector> edge={
    {169.5*mm,-151.*mm},{749.3*mm,-151.*mm},{749.3*mm,-141.*mm},
    {498.5*mm,-141.*mm},{498.5*mm,-10.*mm},{668.4*mm,-10.*mm},
    {668.4*mm,2.*mm},{252.4*mm,2.*mm},{252.4*mm,10.*mm},
    {236.4*mm,10.*mm},{236.4*mm,-10.*mm},{331.3*mm,-10.*mm},
    {331.3*mm,-141.*mm},{169.5*mm,-141.*mm}
  };
  auto* stock=new G4ExtrudedSolid(name+"_Blank",edge,8.*mm,
                                 G4TwoVector(),1.,G4TwoVector(),1.);
  // Window leaves two 16 mm rungs centered at radii 339.3 and 490.5.
  auto* window=new G4Box(name+"_Window",67.6*mm,65.5*mm,10.*mm);
  TOFFrameUnion cuts(name+"_Voids");
  cuts.AddNode(*window,G4Translate3D(414.9*mm,-75.5*mm,0.));
  // Narrow the last 40 mm of the long rail to 14 mm. Preserve the
  // 25 mm long, 10 mm wide neck of the short rail at R=616.9..641.9.
  auto* tip=new G4Box(name+"_TipCut",21.*mm,7.*mm,1.*mm);
  auto* neck=new G4Box(name+"_NeckCut",12.5*mm,8.*mm,2.*mm);
  for(int side:{-1,1}) {
    cuts.AddNode(*tip,G4Translate3D(730.3*mm,-146.*mm,side*8.*mm));
    cuts.AddNode(*neck,G4Translate3D(629.4*mm,-4.*mm,side*7.*mm));
  }
  return new G4SubtractionSolid(name,stock,cuts.Finish());
}

G4Transform3D LadderTransform(unsigned index) {
  return G4RotateZ3D(phiDeg.at(index)*deg)*G4RotateX3D(90.*deg);
}
Solids MakeSolids(const G4String& prefix) {
  return {MakeOuterRing(prefix+"_Outer"), MakeInnerRing(prefix+"_Inner"),
          MakeInnerRing2(prefix+"_Inner2"), MakeLadder(prefix+"_Ladder")};
}

// Optional visual style of the supplied preview. Call after Place().
void SetDisplayColors(const Volumes& v) {
  auto paint=[](G4LogicalVolume* lv,const G4Colour& color){
    G4VisAttributes attributes(color);
    attributes.SetForceSolid(true);
    attributes.SetForceLineSegmentsPerCircle(240);
    lv->SetVisAttributes(attributes);
  };
  paint(v.outer, G4Colour(0.30,0.53,0.68));
  paint(v.inner, G4Colour(0.30,0.53,0.68));
  paint(v.inner2,G4Colour(0.18,0.62,0.56));
  paint(v.ladder,G4Colour(0.18,0.24,0.33));
}
// The caller supplies both materials. Local origin at outer-ring center.
Volumes Place(G4LogicalVolume* mother,G4Material* rings,G4Material* ladders,
                     const G4Transform3D& frameToMother,
                     G4bool checkOverlaps,const G4String& prefix) {
  const auto parts=MakeSolids(prefix);
  Volumes v={new G4LogicalVolume(parts.outer,rings,prefix+"_OuterLV"),
             new G4LogicalVolume(parts.inner,rings,prefix+"_InnerLV"),
             new G4LogicalVolume(parts.inner2,rings,prefix+"_Inner2LV"),
             new G4LogicalVolume(parts.ladder,ladders,prefix+"_LadderLV")};
  auto put=[&](G4LogicalVolume* lv,const G4Transform3D& t,int copy){
    new G4PVPlacement(frameToMother*t,lv,lv->GetName()+"_PV",mother,false,copy,checkOverlaps);
  };
  put(v.outer,G4Transform3D(),0);
  put(v.inner,G4Transform3D(),1);
  put(v.inner2,G4TranslateZ3D(smallZ),2);
  for(unsigned i=0;i<phiDeg.size();++i) put(v.ladder,LadderTransform(i),i);
  return v;
}
} // namespace FTOFFrame
