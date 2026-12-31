#include "../exe/src/XiEventDisplay.C"

int XiViewTest()
{
    using namespace xi_view;
    // Out-of-order rows, one neutral Lambda decay and an unrelated interaction.
    TTree tree("tree","Generated cascades");
    int eventID=71;
    std::vector<int> id{11,1,2,3,4,5,6,7,8,9,10};
    std::vector<int> parent{7,0,0,1,1,3,3,2,2,7,1};
    std::vector<int> pdg{-2212,3312,-3312,3122,-211,2112,111,-3122,211,211,2212};
    std::vector<std::string> process(id.size(),"Decay");
    process[1]=process[2]="primary";
    process.back()="hadElastic";
    std::vector<double> x{-38,0,0,14,14,30,30,-21,-21,-38,91}, y(id.size(),0.), z(id.size(),-450.);
    tree.Branch("eventID",&eventID);
    tree.Branch("G4TrackID",&id);
    tree.Branch("G4TrackParentID",&parent);
    tree.Branch("G4TrackPDG",&pdg);
    tree.Branch("G4TrackCreatorProcess",&process);
    tree.Branch("G4TrackX",&x); tree.Branch("G4TrackY",&y); tree.Branch("G4TrackZ",&z);
    tree.Fill();
    State state;
    state.map.event.id=eventID;
    state.truth=ReadTruth(tree,state.map.event);
    const auto& a=state.truth.side[0];
    const auto& b=state.truth.side[1];
    if (a.primary.value().x!=0 || a.xi.value().x!=14 || a.lambda.value().x!=30 ||
        a.baryon.pdg!=2112 || a.pion.pdg!=111 || a.bachelor.pdg!=-211) return 1;
    if (b.xi.value().x!=-21 || b.lambda.value().x!=-38 || b.baryon.id!=11 ||
        b.baryon.pdg!=-2212 || b.pion.id!=9 || b.bachelor.id!=8) return 2;

    auto& rows=state.input.events[eventID];
    if (state.Selected(0) || state.Selected(1)) return 3;
    rows.cascades={{0,-3312},{1,3312}};
    rows.pairs={{1,0,3.3}};
    if (state.Selected(0)->index!=1 || state.Selected(1)->index!=0) return 4;
    state.group=Cascades;
    if (state.Selected(0) || state.Selected(1)->index!=0) return 5;
    return 0;
}
