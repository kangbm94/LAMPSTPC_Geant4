#include "BTOFFrame.hh"
#include "TOFFrameUnion.hh"

#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Box.hh"
#include "G4ExtrudedSolid.hh"
#include "G4IntersectionSolid.hh"
#include "G4PhysicalConstants.hh"
#include "G4SubtractionSolid.hh"
#include "G4Tubs.hh"
#include "G4TwoVector.hh"
#include "G4VSolid.hh"
#include <cmath>
#include <vector>


// LAMPS BToF frame reconstructed from the eight BToF DWG solids.
namespace BTOFFrame {
namespace {
using Point = G4TwoVector;
using Outline = std::vector<Point>;

// All numeric outline parameters below are millimetres and degrees.
Point polar(double angle, double radial, double tangent=0.) {
  const auto a = angle*deg;
  return Point((radial*std::cos(a)-tangent*std::sin(a))*mm,
               (radial*std::sin(a)+tangent*std::cos(a))*mm);
}
G4ExtrudedSolid* plate(const G4String& name, const Outline& outline, double dz) {
  return new G4ExtrudedSolid(name, outline, 0.5*dz*mm, Point(), 1., Point(), 1.);
}

// Intersection of the end face (12.5 mm from a bar axis) with the
// adjacent inner flat. The flat normal is 3.75 degrees from that axis.
double endRadius(double apothem) {
  return (apothem-12.5*std::sin(3.75*deg))/std::cos(3.75*deg);
}

// Type 1 has five inner flats, type 2 has six. Both are generated about
// +Y. The upper edge is extended past the cylindrical turning radius for
// an exact circular trim. There are no coincident Boolean end faces.
Outline arcBlank(int flats, double apothem) {
  const double half = flats*3.75;
  const double r = endRadius(apothem);
  Outline p;
  p.push_back(polar(90.-half,800.,12.5));
  p.push_back(polar(90.-half,r,12.5));
  for (int i=1;i<flats;++i)
    p.push_back(polar(90.-half+7.5*i,apothem/std::cos(3.75*deg)));
  p.push_back(polar(90.+half,r,-12.5));
  p.push_back(polar(90.+half,800.,-12.5));
  // The chord at 800 mm would otherwise cut into the 755.5 mm outer arc.
  p.push_back(Point(0.,820.*mm));
  return p;
}

// Type 3 at the lower left. Reflect about x=0 to make its right partner.
// The middle end has a 6 mm stem and 26 x 20 mm return. Keep both.
Outline endBlank(bool middle, bool right) {
  const double apothem = middle ? 713.5 : 722.;
  const double x = middle ? 226. : 220.;
  const double y = -(apothem-x*std::sin(22.5*deg))/std::cos(22.5*deg);
  Outline p{polar(243.75,800.,12.5), polar(243.75,endRadius(apothem),12.5),
            Point(-x*mm,y*mm)};
  if (middle) {
    p.emplace_back(-226.*mm,-555.*mm);
    p.emplace_back(-200.*mm,-555.*mm);
    p.emplace_back(-200.*mm,-575.*mm);
    p.emplace_back(-220.*mm,-575.*mm);
  }
  p.emplace_back(-220.*mm,-800.*mm);
  if (right) for (auto& v:p) v.setX(-v.x());
  return p;
}

G4VSolid* segmented(const G4String& name, bool middle, G4double endOffset) {
  const double a = middle ? 713.5 : 722.;
  auto* trim = new G4Tubs(name+"_Trim",0.,755.5*mm,12.*mm,0.,CLHEP::twopi);
  auto make = [&](const G4String& suffix, const Outline& shape, double thickness) {
    auto* blank = plate(name+suffix+"_Blank",shape,thickness);
    return new G4IntersectionSolid(name+suffix,blank,trim);
  };
  auto* crown = make("_1",arcBlank(5,a),10.);
  auto* side  = make("_2",arcBlank(6,a),10.);
  auto* left  = make("_3L",endBlank(middle,false),middle ? 20. : 10.);
  auto* right = make("_3R",endBlank(middle,true),middle ? 20. : 10.);
  TOFFrameUnion ring(name);
  auto add = [&](G4VSolid* solid, double angle, G4double z) {
    G4RotationMatrix rot;
    rot.rotateZ(angle*deg);
    ring.AddNode(*solid,G4Transform3D(rot,G4ThreeVector(0.,0.,z)));
  };
  // One navigable solid per ring. Retain the eight 25 mm bar passages.
  // Traverse from lower left via +Y to lower right, 3-2-2-2-1-2-2-2-3.
  add(left,0.,endOffset);
  for (double angle:{131.25,86.25,41.25}) add(side,angle,0.);
  add(crown,0.,0.);
  for (double angle:{-41.25,-86.25,-131.25}) add(side,angle,0.);
  add(right,0.,endOffset);
  return ring.Finish();
}
} // namespace

// Single 20 mm plate, centered at local z=0. The outer 48-flat profile
// has eight small 15 mm seats. The inner octagon has 600 mm apothem.
// Both contours terminate at the 440 mm bottom opening.
G4VSolid* MakeUpRing(const G4String& name) {
  const double y = -(694.-220.*std::sin(15.*deg))/std::cos(15.*deg);
  const double rv = 694./std::cos(3.75*deg);
  const double seatEdge = (694.-7.5*std::sin(3.75*deg))/std::cos(3.75*deg);
  Outline p{Point(220.*mm,y*mm)};
  for (int i=0;i<=43;++i) {
    const double a=-71.25+7.5*i;
    if (i==1 || i==7 || i==13 || i==19 || i==24 || i==30 || i==36 || i==42) {
      p.push_back(polar(a,seatEdge,-7.5));
      p.push_back(polar(a,694.5,-7.5));
      p.push_back(polar(a,694.5, 7.5));
      p.push_back(polar(a,seatEdge, 7.5));
    } else p.push_back(polar(a,rv));
  }
  p.emplace_back(-220.*mm,y*mm);
  p.emplace_back(-220.*mm,-600.*mm);
  for (int i=0;i<8;++i) p.push_back(polar(247.5-45.*i,600./std::cos(22.5*deg)));
  p.emplace_back(220.*mm,-600.*mm);
  return plate(name,p,20.);
}

// Main 10 mm plates centered at z=0. Preserve the as-filed Z offsets
// relative to the main plate centers. Pass 0*mm for coplanar midplanes.
G4VSolid* MakeMiddleRing(const G4String& name,
                                G4double endOffset) {
  return segmented(name,true,endOffset);
}
G4VSolid* MakeDownRing(const G4String& name,
                              G4double endOffset) {
  return segmented(name,false,endOffset);
}

// BToF_bar_0214. Local (0,0,0) is DWG (12.5,17.5,500) mm.
// Open face at -Y, web at +Y. The void and the relief inherit the
// mother material. The cutters overrun the open faces by 1 mm.
G4VSolid* MakeBar(const G4String& name) {
  auto* stock = new G4Box(name+"_Stock",12.5*mm,17.5*mm,1000.*mm);
  auto* slot  = new G4Box(name+"_Void",7.5*mm,15.5*mm,1001.*mm);
  auto* u = new G4SubtractionSolid(name+"_Channel",stock,slot,nullptr,
                                 G4ThreeVector(0.,-3.*mm,0.));
  // Remove 3 mm from the open tips up to DWG z=103.8 mm.
  const auto z0=-1001.*mm, z1=-396.2*mm;
  auto* relief=new G4Box(name+"_Relief",13.5*mm,2.*mm,(z1-z0)/2.);
  return new G4SubtractionSolid(name,u,relief,nullptr,
                               G4ThreeVector(0.,-16.5*mm,(z0+z1)/2.));
}

// Reuse the middle solid for rings 2 and 3, and the bar for all eight slots.
Solids MakeSolids(const G4String& prefix) {
  return {MakeUpRing(prefix+"_Up"),MakeMiddleRing(prefix+"_Middle"),
          MakeDownRing(prefix+"_Down"),MakeBar(prefix+"_Bar")};
}

// Joint index 0..7 runs clockwise from the lower left via the crown.
constexpr std::array<double,8> jointPhiDeg = {
  243.75,198.75,153.75,108.75,71.25,26.25,-18.75,-63.75
};
G4Transform3D BarTransform(unsigned index, G4double radius, G4double z,
                                  bool webOut) {
  const auto phi=jointPhiDeg.at(index)*deg;
  G4RotationMatrix r;
  r.rotateZ(phi+(webOut ? -90. : 90.)*deg);
  return G4Transform3D(r,G4ThreeVector(radius*std::cos(phi),radius*std::sin(phi),z));
}

// One logical volume for both middle rings and one for all bars.
// frameToMother maps the bar-midpoint plane and the beam axis into mother.
Volumes Place(G4LogicalVolume* mother,G4Material* ringMaterial,
                  G4Material* barMaterial, const Layout& cfg,
                  const G4Transform3D& frameToMother,
                  G4bool checkOverlaps, const G4String& prefix) {
  auto* up = new G4LogicalVolume(MakeUpRing(prefix+"_Up"),ringMaterial,prefix+"_UpLV");
  auto* mid = new G4LogicalVolume(MakeMiddleRing(prefix+"_Middle",cfg.middleEndOffset),
                                  ringMaterial,prefix+"_MiddleLV");
  auto* down = new G4LogicalVolume(MakeDownRing(prefix+"_Down",cfg.downEndOffset),
                                   ringMaterial,prefix+"_DownLV");
  auto* bar = new G4LogicalVolume(MakeBar(prefix+"_Bar"),barMaterial,prefix+"_BarLV");
  auto place = [&](G4LogicalVolume* lv,const G4Transform3D& t,G4int copy){
    new G4PVPlacement(frameToMother*t,lv,lv->GetName()+"_PV",mother,
                      false,copy,checkOverlaps);
  };
  place(up,G4TranslateZ3D(cfg.upZ),0);
  place(mid,G4TranslateZ3D(cfg.middle1Z),1);
  place(mid,G4TranslateZ3D(cfg.middle2Z),2);
  place(down,G4TranslateZ3D(cfg.downZ),3);
  for (unsigned i=0;i<jointPhiDeg.size();++i)
    place(bar,BarTransform(i,cfg.barRadius,0.,cfg.webOut),i);
  return {up,mid,down,bar};
}
} // namespace BTOFFrame
