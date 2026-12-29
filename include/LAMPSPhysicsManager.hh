#ifndef LAMPS_PHYSICS_MANAGER_HH
#define LAMPS_PHYSICS_MANAGER_HH

class G4VModularPhysicsList;

class LAMPSPhysicsManager
{
public:
    static void PrepareData();
    static void RegisterPhysics(G4VModularPhysicsList& list);
};

#endif
