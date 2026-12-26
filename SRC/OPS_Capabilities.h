/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

#ifndef OPS_Capabilities_h
#define OPS_Capabilities_h

// What the command capabilities answers: names of abilities a script can ask for
// before it relies on them, in place of comparing version numbers. A name is
// added with the ability and never changes its meaning. A program without the
// command has none of them.

static const char *const OPS_CAPABILITIES[] = {
    "startAcceleration",           // the command of this name
    "resetRestartsIntegrator",     // after reset the integrator starts again from the nodes
    "newIntegratorGoesOnAlongPath" // a new path-following integrator goes on beyond a limit point
};

static const int OPS_NUM_CAPABILITIES = sizeof(OPS_CAPABILITIES)/sizeof(OPS_CAPABILITIES[0]);

#endif
