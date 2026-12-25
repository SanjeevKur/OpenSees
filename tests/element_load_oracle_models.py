"""The models and element loads of the agreement oracle (test_element_load_agreement.py).

MODELS: one small model per element class, the class's element at tag `ele` (1,
except the IGA patch, 0), built from one spec in Python and in Tcl. Each spec was
run in both front ends on a build without the definition-time check: the model
analyzes one static step under a nodal load, and getEleClassTags(ele) gives the
class's ELE_TAG. A class a front end cannot build carries the reason (`no_python`,
`no_tcl`), measured, not assumed.

PY_LOADS / TCL_LOADS: every element load type the eleLoad command of that front
end can create (OpenSeesPatternCommands.cpp OPS_ElementalLoad, TclModelBuilder.cpp
TclCommand_addElementalLoad), one form each, the form chosen by the model's
dimension. A form the parser rejects for a model (-beamTemp outside 2-D) is
recorded as such ("parse"), so every type is tried on every class.

Load types no script can give to an element: LysmerVelocityLoader (no eleLoad form
creates it); NodalThermalAction (a node-based thermal action) and
ThermalActionWrapper, which only Tcl creates and which cannot reach an element
today (see TCL_LOADS). Tcl has no -beamUniformMoment and no -IGAFollowerLoad.
"""

from dataclasses import dataclass


# ---------------------------------------------------------------- the loads

PY_LOADS = (
    "beamUniform",          # Beam2dUniformLoad / Beam3dUniformLoad
    "beamUniformPartial",   # Beam2dPartialUniformLoad / Beam3dPartialUniformLoad
    "beamUniformMoment",    # BeamUniformMoment
    "beamPoint",            # Beam2dPointLoad / Beam3dPointLoad
    "beamThermal",          # Beam2dThermalAction / Beam3dThermalAction
    "beamTemp",             # Beam2dTempLoad (2-D only)
    "selfWeight",           # SelfWeight
    "BrickW",               # BrickSelfWeight
    "surfaceLoad",          # SurfaceLoader
    "IGAFollowerLoad",      # IGAFollowerLoad
    "shellThermal",         # ShellThermalAction
)

# Tcl's node-based thermal loads cannot reach an element today: a nodal thermal
# action never registers on its node (Node::setNodalThermalActionPtr has no caller),
# so `-ThermalWrapper` is refused by the parser ("empty nodalThermalAction") and
# `-beamThermal -source -node` crashes at analyze. The wrapper stays (its refusal
# is recorded); the node-based beam form is left out, or it would end the run.
TCL_LOADS = (
    "beamUniform", "beamUniformPartial", "beamPoint", "beamThermal", "beamTemp",
    "selfWeight", "BrickW", "surfaceLoad", "shellThermal",
    "thermalWrapper",       # ThermalActionWrapper over the element's nodal thermal actions
)


def _args(load, ndm):
    two = ndm == 2
    return {
        "beamUniform": ("-beamUniform", -10.0, 1.0) if two else ("-beamUniform", -10.0, -5.0, 1.0),
        "beamUniformPartial": (("-beamUniform", -10.0, 1.0, 0.2, 0.8) if two
                               else ("-beamUniform", -10.0, -5.0, 1.0, 0.2, 0.8)),
        "beamUniformMoment": ("-beamUniformMoment", 5.0) if two else ("-beamUniformMoment", 1.0, 2.0, 5.0),
        "beamPoint": ("-beamPoint", -10.0, 0.5, 1.0) if two else ("-beamPoint", -10.0, -5.0, 0.5, 1.0),
        "beamThermal": ("-beamThermal", 10.0, -0.1, 30.0, 0.1),
        "beamTemp": ("-beamTemp", 10.0),
        "selfWeight": ("-selfWeight", 0.0, -9.81) if two else ("-selfWeight", 0.0, 0.0, -9.81),
        "BrickW": ("-BrickW",),
        "surfaceLoad": ("-surfaceLoad",),
        "IGAFollowerLoad": ("-IGAFollowerLoad", 0.5, 0.5, 0.0, 0.0, -1.0),
        "shellThermal": ("-shellThermal", 10.0, -0.1, 30.0, 0.1),
    }[load]


def load_fits(load, model):
    """Every load is tried on every model: the parser and the element decide."""
    return True


def py_load_args(load, model, ops):
    """The arguments after `eleLoad -ele <ele> -type` for `load` in `model`."""
    return _args(load, model.ndm)


def tcl_load_command(load, model):
    """The Tcl commands that give the model's element the load `load` (inside a pattern)."""
    ele = model.ele
    if load == "thermalWrapper":
        # nodes 1 and 2 exist in every model (eleNodes of the IGA patch, a
        # Subdomain, is empty, and -ThermalWrapper -node with no tag crashes Tcl)
        return ("foreach n {1 2} {load $n -nodalThermal 10.0 -0.1 30.0 0.1}; "
                "eleLoad -ele %d -type -ThermalWrapper -node 1 2" % ele)
    return "eleLoad -ele %d -type " % ele + " ".join(
        a if isinstance(a, str) else repr(float(a)) for a in _args(load, model.ndm))


# ---------------------------------------------------------------- running a spec

def _run(ops, steps):
    for st in steps:
        if st[0] == "{":                      # a block: header, then its commands
            getattr(ops, st[1][0])(*st[1][1:])
            for kid in st[2]:
                getattr(ops, kid[0])(*kid[1:])
        else:
            getattr(ops, st[0])(*st[1:])


def _tcl_word(a):
    return repr(a) if isinstance(a, float) else str(a)


def _tcl(steps):
    out = []
    for st in steps:
        if st[0] == "{":
            out.append(" ".join(_tcl_word(a) for a in st[1]) + " {")
            out += ["    " + " ".join(_tcl_word(a) for a in kid) for kid in st[2]]
            out.append("}")
        else:
            out.append(" ".join(_tcl_word(a) for a in st))
    return "\n".join(out)


@dataclass(frozen=True)
class Model:
    ndm: int
    ele: int
    steps: tuple
    tcl_steps: tuple
    no_python: str = ""       # why Python cannot build it ("" = it can)
    no_tcl: str = ""          # why Tcl cannot
    tcl_once: str = ""        # why Tcl can build it only once per process ("" = it can rebuild)

    def py_build(self, ops):
        _run(ops, self.steps)

    @property
    def tcl_build(self):
        return _tcl(self.tcl_steps)


# ---------------------------------------------------------------- the specs

E = 200.0e6
NU = 0.3
G = 80.0e6
A = 0.01
I = 1.0e-4
J = 2.0e-4


def frame2d(ndf=3, L=2.0):
    return [("model", "basic", "-ndm", 2, "-ndf", ndf),
            ("node", 1, 0.0, 0.0), ("node", 2, L, 0.0),
            ("fix", 1, *([1] * ndf))]


def frame3d(ndf=6, L=2.0):
    return [("model", "basic", "-ndm", 3, "-ndf", ndf),
            ("node", 1, 0.0, 0.0, 0.0), ("node", 2, L, 0.0, 0.0),
            ("fix", 1, *([1] * ndf))]


T2 = ("geomTransf", "Linear", 1)
T3 = ("geomTransf", "Linear", 1, 0.0, 0.0, 1.0)
SEC2 = ("section", "Elastic", 1, E, A, I)
SEC2V = ("section", "Elastic", 1, E, A, I, G, 0.833)          # with shear (Timoshenko)
SEC3 = ("section", "Elastic", 1, E, A, I, I, G, J)
SEC3V = ("section", "Elastic", 1, E, A, I, I, G, J, 0.833, 0.833)
BI = ("beamIntegration", "Lobatto", 1, 1, 5)


def beam2d(cmd, sec=SEC2, extra=()):
    return frame2d() + [T2, sec, BI, ("element", cmd, 1, 1, 2, 1, 1, *extra)]


def beam3d(cmd, sec=SEC3, extra=()):
    return frame3d() + [T3, sec, BI, ("element", cmd, 1, 1, 2, 1, 1, *extra)]


def quad_nodes(ndf=2):
    return [("model", "basic", "-ndm", 2, "-ndf", ndf),
            ("node", 1, 0.0, 0.0), ("node", 2, 1.0, 0.0),
            ("node", 3, 1.0, 1.0), ("node", 4, 0.0, 1.0)]


ND2 = ("nDMaterial", "ElasticIsotropic", 1, E, NU)
ND3 = ("nDMaterial", "ElasticIsotropic", 1, E, NU)


def brick_nodes(ndf=3):
    xyz = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
           (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    return [("model", "basic", "-ndm", 3, "-ndf", ndf)] + [
        ("node", i + 1, float(x), float(y), float(z)) for i, (x, y, z) in enumerate(xyz)]


def fix_nodes(nodes, ndf, mask=None):
    mask = mask or [1] * ndf
    return [("fix", n, *mask) for n in nodes]


def shell_nodes():
    return [("model", "basic", "-ndm", 3, "-ndf", 6),
            ("node", 1, 0.0, 0.0, 0.0), ("node", 2, 1.0, 0.0, 0.0),
            ("node", 3, 1.0, 1.0, 0.0), ("node", 4, 0.0, 1.0, 0.0),
            ("fix", 1, 1, 1, 1, 1, 1, 1), ("fix", 2, 1, 1, 1, 1, 1, 1)]


def tri_nodes():
    return [("model", "basic", "-ndm", 3, "-ndf", 6),
            ("node", 1, 0.0, 0.0, 0.0), ("node", 2, 1.0, 0.0, 0.0), ("node", 3, 1.0, 1.0, 0.0),
            ("fix", 1, 1, 1, 1, 1, 1, 1), ("fix", 2, 1, 1, 1, 1, 1, 1)]


SHSEC = ("section", "ElasticMembranePlateSection", 1, E, NU, 0.1, 0.0)

# 20-node brick node coordinates (corners 1-8, mid-edge 9-20, OpenSees order)
B20 = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
       (.5, 0, 0), (1, .5, 0), (.5, 1, 0), (0, .5, 0),
       (.5, 0, 1), (1, .5, 1), (.5, 1, 1), (0, .5, 1),
       (0, 0, .5), (1, 0, .5), (1, 1, .5), (0, 1, .5)]

TET4 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
TET10 = TET4 + [(.5, 0, 0), (.5, .5, 0), (0, .5, 0), (0, 0, .5), (.5, 0, .5), (0, .5, .5)]


def nodes3(coords, start=1):
    return [("node", start + i, float(x), float(y), float(z)) for i, (x, y, z) in enumerate(coords)]


MODELS = {}


def S(cls, ndm, steps, ele=1, tcl_steps=None, no_python="", no_tcl="", tcl_once=""):
    MODELS[cls] = Model(ndm, ele, tuple(steps), tuple(tcl_steps if tcl_steps is not None else steps),
                        no_python, no_tcl, tcl_once)


NOT_IN_PY = "element command unknown to OpenSeesPy (Tcl only)"

# ================================================================ 2-D beams
S("ElasticBeam2d", 2, frame2d() + [T2, ("element", "elasticBeamColumn", 1, 1, 2, A, E, I, 1)])
S("ElasticForceBeamColumn2d", 2, beam2d("elasticForceBeamColumn"))
S("ForceBeamColumn2d", 2, beam2d("forceBeamColumn"))
S("DispBeamColumn2d", 2, beam2d("dispBeamColumn"))
S("DispBeamColumnNL2d", 2, beam2d("dispBeamColumnNL"))
S("DispBeamColumn2dThermal", 2, beam2d("dispBeamColumnThermal"))
S("ForceBeamColumn2dThermal", 2, beam2d("forceBeamColumnThermal"))
S("ForceBeamColumnCBDI2d", 2, beam2d("forceBeamColumnCBDI"))
S("DispBeamColumn2dWithSensitivity", 2, beam2d("dispBeamColumnWithSensitivity"))
S("MixedBeamColumn2d", 2, beam2d("mixedBeamColumn"))
S("TimoshenkoBeamColumn2d", 2, beam2d("timoshenkoBeamColumn", SEC2V))
S("ElasticTimoshenkoBeam2d", 2,
  frame2d() + [T2, ("element", "ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, I, 0.833 * A, 1)])
S("ModElasticBeam2d", 2,
  frame2d() + [T2, ("element", "ModElasticBeam2d", 1, 1, 2, A, E, I, 4.0, 4.0, 2.0, 1)])
S("ComponentElement2d", 2,
  frame2d() + [T2, ("element", "componentElement", 1, 1, 2, A, E, I, 1, "-k", 1.0e12, 1.0e12)])
# the element needs 4 dof per node, but the Python parser demands model ndf 3 at the
# element command: the model is switched to ndf 3 just before it (Tcl takes ndf 4)
_WARP2 = frame2d(ndf=4) + [("geomTransf", "Corotational", 1),
                           ("section", "ElasticWarpingShear", 1, E, A, I, G, 0.833, J, 1.0e-6, 1.0e-6), BI]
S("ElasticForceBeamColumnWarping2d", 2,
  _WARP2 + [("model", "basic", "-ndm", 2, "-ndf", 3),
            ("element", "elasticForceBeamColumnWarping", 1, 1, 2, 1, 1)],
  tcl_steps=_WARP2 + [("element", "elasticForceBeamColumnWarping", 1, 1, 2, 1, 1)])
S("ForceBeamColumnWarping2d", 2, _WARP2 + [("element", "forceBeamColumnWarping", 1, 1, 2, 1, 1)])
S("AxEqDispBeamColumn2d", 2,
  frame2d() + [T2, SEC2, ("element", "AxEqDispBeamColumn2d", 1, 1, 2, 5, 1, 1, 1.0e-6)],
  no_python=NOT_IN_PY)
S("BeamColumnwLHNMYS", 2, frame2d() + [T2, ("element", "beamColumn2DwLHNMYS", 1, 1, 2, A, E, I, 1)],
  no_python="not registered (OpenSeesElementCommands.cpp has no entry)",
  no_tcl="behind #if _HAVE_LHNMYS, and the branch calls a function other than the one in BeamColumnwLHNMYS.cpp")
S("DispBeamColumn2dInt", 2,
  frame2d() + [("geomTransf", "LinearInt", 1),
               ("uniaxialMaterial", "Elastic", 1, E), ("uniaxialMaterial", "Elastic", 2, G),
               ("{", ("section", "FiberInt", 1, "-NStrip", 1, 0.1, 1, 0.1, 1, 0.1),
                [("fiber", -0.05, 0.0, A / 3, 1), ("fiber", 0.0, 0.0, A / 3, 1), ("fiber", 0.05, 0.0, A / 3, 1),
                 ("Hfiber", 0.0, 0.0, A, 2)]),
               ("element", "dispBeamColumnInt", 1, 1, 2, 5, 1, 1, 0.4)],
  no_python="the FiberInt section and the LinearInt transformation exist only in Tcl",
  no_tcl="builds (class tag 79) but analyze returns -3: the section tangent is 0/0 at zero strain "
         "(FiberSection2dInt.cpp:1661)")

# ================================================================ 3-D beams
S("ElasticBeam3d", 3, frame3d() + [T3, ("element", "elasticBeamColumn", 1, 1, 2, A, E, G, J, I, I, 1)])
S("ElasticForceBeamColumn3d", 3, beam3d("elasticForceBeamColumn"))
S("ForceBeamColumn3d", 3, beam3d("forceBeamColumn"))
S("DispBeamColumn3d", 3, beam3d("dispBeamColumn"))
S("DispBeamColumnNL3d", 3, beam3d("dispBeamColumnNL"),
  no_tcl="at ndm 3 Tcl's dispBeamColumnNL creates a ForceBeamColumn3d (class tag 74)")
S("DispBeamColumn3dThermal", 3, beam3d("dispBeamColumnThermal"))
S("ForceBeamColumn3dThermal", 3, beam3d("forceBeamColumnThermal"))
S("ForceBeamColumnCBDI3d", 3, beam3d("forceBeamColumnCBDI"),
  no_tcl="at ndm 3 Tcl's forceBeamColumnCBDI creates a ForceBeamColumn3d (class tag 74)")
S("DispBeamColumn3dWithSensitivity", 3, beam3d("dispBeamColumnWithSensitivity"))
S("MixedBeamColumn3d", 3, beam3d("mixedBeamColumn"))
S("TimoshenkoBeamColumn3d", 3, beam3d("timoshenkoBeamColumn", SEC3V))
S("DispBeamColumn3dID", 3, beam3d("dispBeamColumn3dID"),
  no_python="dispBeamColumn3dID never returns: the wrapper at OpenSeesElementCommands.cpp:594 calls "
            "itself (unqualified OPS_DispBeamColumn3dID inside the anonymous namespace)",
  no_tcl="command unknown to Tcl")
# the Asym elements need the 5-component FiberAsym section (an Elastic section is
# singular); a 10 x 10 fibre grid (with 4 fibres MixedBeamColumnAsym3d does not converge)
ASYMSEC = [("uniaxialMaterial", "Elastic", 1, E),
           ("{", ("section", "FiberAsym", 1, 0.0, 0.0, "-GJ", G * J),
            [("fiber", round(-0.045 + 0.01 * i, 4), round(-0.045 + 0.01 * j, 4), A / 100, 1)
             for i in range(10) for j in range(10)])]
for _c, _k in (("DispBeamColumnAsym3d", "dispBeamColumnAsym"), ("MixedBeamColumnAsym3d", "mixedBeamColumnAsym")):
    S(_c, 3, frame3d() + [T3] + ASYMSEC + [BI, ("element", _k, 1, 1, 2, 1, 1)],
      tcl_steps=frame3d() + [T3] + ASYMSEC + [("element", _k, 1, 1, 2, 5, 1, 1)])
S("ElasticTimoshenkoBeam3d", 3,
  frame3d() + [T3, ("element", "ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, J, I, I, 0.833 * A, 0.833 * A, 1)])
S("ModElasticBeam3d", 3,
  frame3d() + [T3, ("element", "ModElasticBeam3d", 1, 1, 2, A, E, G, J, I, I,
                    4.0, 4.0, 2.0, 4.0, 4.0, 2.0, 1)])
S("ComponentElement3d", 3,
  frame3d() + [T3, ("element", "componentElement", 1, 1, 2, A, E, G, J, I, I, 1,
                    "-k", 1.0e12, 1.0e12, 1.0e12, 1.0e12)])
S("ElasticBeamWarping3d", 3,
  frame3d(ndf=7) + [("geomTransf", "Corotational", 1, 0.0, 0.0, 1.0),
                    ("element", "elasticBeamColumnWarping", 1, 1, 2, A, E, G, J, I, I, 1, 1.0e-6)],
  no_tcl="Tcl's geomTransf refuses ndf 7 and the element command does not exist in Tcl")
S("DispBeamColumnWarping3d", 3,
  frame3d(ndf=7) + [("geomTransf", "Corotational", 1, 0.0, 0.0, 1.0), ("uniaxialMaterial", "Elastic", 1, E),
                    ("{", ("section", "FiberWarping", 1, "-GJ", G * J),
                     [("fiber", -0.05, -0.05, A / 4, 1), ("fiber", 0.05, -0.05, A / 4, 1),
                      ("fiber", 0.05, 0.05, A / 4, 1), ("fiber", -0.05, 0.05, A / 4, 1)]),
                    BI, ("element", "dispBeamColumnWarping", 1, 1, 2, 1, 1)],
  no_tcl="Tcl's geomTransf refuses ndf 7 and the element command does not exist in Tcl")
S("Pipe", 3,
  frame3d() + [("uniaxialMaterial", "Pipe", 1, 1, 20.0, E, NU, 1.2e-5),
               ("section", "Pipe", 1, 0.3, 0.01),
               ("element", "pipe", 1, 1, 2, 1, 1)],
  no_tcl="Tcl has no Pipe material, Pipe section or pipe element command")
S("CurvedPipe", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 6),
   ("node", 1, 0.0, 0.0, 0.0), ("node", 2, 1.0, 1.0, 0.0), ("fix", 1, 1, 1, 1, 1, 1, 1),
   ("uniaxialMaterial", "Pipe", 1, 1, 20.0, E, NU, 1.2e-5),
   ("section", "Pipe", 1, 0.3, 0.01),
   ("element", "CurvedPipe", 1, 1, 2, 1, 1, 0.0, 1.0, 0.0)],
  no_tcl="Tcl has no Pipe material, Pipe section or CurvedPipe element command")
# two taut cables (L0 4.99 < chord 5), middle node 2 free; a single cable with one
# free end never converges (the unloaded self-weight state is not in equilibrium)
S("CatenaryCable", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3),
   ("node", 1, 0.0, 0.0, 0.0), ("node", 2, 5.0, 0.0, 0.0), ("node", 3, 10.0, 0.0, 0.0),
   ("fix", 1, 1, 1, 1), ("fix", 3, 1, 1, 1),
   ("element", "CatenaryCable", 1, 1, 2, 0.1, E, A, 4.99, 0.0, 0.0, 0.0, 1.0e-8, 10, 0),
   ("element", "CatenaryCable", 2, 2, 3, 0.1, E, A, 4.99, 0.0, 0.0, 0.0, 1.0e-8, 10, 0)])

# ================================================================ continuum / shells
S("FourNodeQuad", 2,
  quad_nodes() + fix_nodes([1, 2], 2) + [ND2, ("element", "quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)])
S("FourNodeQuadWithSensitivity", 2,
  quad_nodes() + fix_nodes([1, 2], 2) + [ND2, ("element", "quadWithSensitivity", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)])
S("EnhancedQuad", 2,
  quad_nodes() + fix_nodes([1, 2], 2) + [ND2, ("element", "enhancedQuad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)])
S("ConstantPressureVolumeQuad", 2,
  quad_nodes() + fix_nodes([1, 2], 2) + [ND2, ("element", "bbarQuad", 1, 1, 2, 3, 4, 1.0, 1)])
S("SSPquad", 2,
  quad_nodes() + fix_nodes([1, 2], 2) + [ND2, ("element", "SSPquad", 1, 1, 2, 3, 4, 1, "PlaneStress", 1.0)])
S("Tri31", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 2), ("node", 1, 0.0, 0.0), ("node", 2, 1.0, 0.0),
   ("node", 3, 0.0, 1.0)] + fix_nodes([1, 2], 2) +
  [ND2, ("element", "tri31", 1, 1, 2, 3, 1.0, "PlaneStress", 1)])
S("SixNodeTri", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 2), ("node", 1, 0.0, 0.0), ("node", 2, 1.0, 0.0),
   ("node", 3, 0.0, 1.0), ("node", 4, 0.5, 0.0), ("node", 5, 0.5, 0.5), ("node", 6, 0.0, 0.5)]
  + fix_nodes([1, 2, 4], 2) + [ND2, ("element", "tri6n", 1, 1, 2, 3, 4, 5, 6, 1.0, "PlaneStress", 1)])
S("EightNodeQuad", 2,
  quad_nodes() + [("node", 5, 0.5, 0.0), ("node", 6, 1.0, 0.5), ("node", 7, 0.5, 1.0), ("node", 8, 0.0, 0.5)]
  + fix_nodes([1, 2, 5], 2) + [ND2, ("element", "quad8n", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1.0, "PlaneStress", 1)])
S("NineNodeQuad", 2,
  quad_nodes() + [("node", 5, 0.5, 0.0), ("node", 6, 1.0, 0.5), ("node", 7, 0.5, 1.0), ("node", 8, 0.0, 0.5),
                  ("node", 9, 0.5, 0.5)]
  + fix_nodes([1, 2, 5], 2) + [ND2, ("element", "quad9n", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1.0, "PlaneStress", 1)])
# a membrane: the out-of-plane dof of nodes 3 and 4 is fixed
S("FourNodeQuad3d", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3), ("node", 1, 0.0, 0.0, 0.0), ("node", 2, 1.0, 0.0, 0.0),
   ("node", 3, 1.0, 1.0, 0.0), ("node", 4, 0.0, 1.0, 0.0)] + fix_nodes([1, 2], 3)
  + fix_nodes([3, 4], 3, [0, 0, 1]) + [ND2, ("element", "quad3d", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)])
# u-p elements: the pore-pressure dof is fixed
S("FourNodeQuadUP", 2,
  quad_nodes(3) + fix_nodes([1, 2], 3) + fix_nodes([3, 4], 3, [0, 0, 1]) +
  [ND2, ("element", "quadUP", 1, 1, 2, 3, 4, 1.0, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4)])
# nodes 1, 2, 4 fully fixed: with only 1, 2 the single B-bar u-p quad has a
# near-zero-energy x mode of its top edge
S("BBarFourNodeQuadUP", 2,
  quad_nodes(3) + fix_nodes([1, 2, 4], 3) + fix_nodes([3], 3, [0, 0, 1]) +
  [ND2, ("element", "bbarQuadUP", 1, 1, 2, 3, 4, 1.0, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4)])
S("SSPquadUP", 2,
  quad_nodes(3) + fix_nodes([1, 2], 3) + fix_nodes([3, 4], 3, [0, 0, 1]) +
  [ND2, ("element", "SSPquadUP", 1, 1, 2, 3, 4, 1, 1.0, 2.2e6, 1.0, 1.0e-4, 1.0e-4, 0.5, 1.0e-5)])
# corner nodes ndf 3 (p fixed), mid nodes ndf 2
S("NineFourNodeQuadUP", 2,
  quad_nodes(3) + [("model", "basic", "-ndm", 2, "-ndf", 2),
                   ("node", 5, 0.5, 0.0), ("node", 6, 1.0, 0.5), ("node", 7, 0.5, 1.0), ("node", 8, 0.0, 0.5),
                   ("node", 9, 0.5, 0.5),
                   ("model", "basic", "-ndm", 2, "-ndf", 3)]
  + fix_nodes([1, 2], 3) + fix_nodes([3, 4], 3, [0, 0, 1]) + fix_nodes([5], 2) +
  [ND2, ("element", "9_4_QuadUP", 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 1.0, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4)])
S("Brick", 3,
  brick_nodes() + fix_nodes([1, 2, 3, 4], 3) + [ND3, ("element", "stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)])
S("BbarBrick", 3,
  brick_nodes() + fix_nodes([1, 2, 3, 4], 3) + [ND3, ("element", "bbarBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)])
S("BbarBrickWithSensitivity", 3,
  brick_nodes() + fix_nodes([1, 2, 3, 4], 3) +
  [ND3, ("element", "bbarBrickWithSensitivity", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)])
S("SSPbrick", 3,
  brick_nodes() + fix_nodes([1, 2, 3, 4], 3) + [ND3, ("element", "SSPbrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)])
S("BrickUP", 3,
  brick_nodes(4) + fix_nodes([1, 2, 3, 4], 4) + fix_nodes([5, 6, 7, 8], 4, [0, 0, 0, 1]) +
  [ND3, ("element", "brickUP", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4, 1.0e-4)])
S("BBarBrickUP", 3,
  brick_nodes(4) + fix_nodes([1, 2, 3, 4], 4) + fix_nodes([5, 6, 7, 8], 4, [0, 0, 0, 1]) +
  [ND3, ("element", "bbarBrickUP", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4, 1.0e-4)])
S("SSPbrickUP", 3,
  brick_nodes(4) + fix_nodes([1, 2, 3, 4], 4) + fix_nodes([5, 6, 7, 8], 4, [0, 0, 0, 1]) +
  [ND3, ("element", "SSPbrickUP", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4, 1.0e-4, 0.5, 1.0e-5)])
S("Twenty_Node_Brick", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(B20) + fix_nodes([1, 2, 3, 4, 9, 10, 11, 12], 3) +
  [ND3, ("element", "20NodeBrick", 1, *range(1, 21), 1, 0.0, 0.0, 0.0)])
# corner nodes ndf 4 (p fixed), mid nodes ndf 3
S("TwentyEightNodeBrickUP", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 4)] + nodes3(B20[:8]) +
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(B20[8:], 9) +
  [("model", "basic", "-ndm", 3, "-ndf", 4)] +
  fix_nodes([1, 2, 3, 4], 4) + fix_nodes([5, 6, 7, 8], 4, [0, 0, 0, 1]) + fix_nodes([9, 10, 11, 12], 3) +
  [ND3, ("element", "20_8_BrickUP", 1, *range(1, 21), 1, 2.2e6, 1.0, 1.0e-4, 1.0e-4, 1.0e-4, 0.0, 0.0, 0.0)])
S("FourNodeTetrahedron", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(TET4) + fix_nodes([1, 2, 3], 3) +
  [ND3, ("element", "FourNodeTetrahedron", 1, 1, 2, 3, 4, 1)])
S("TenNodeTetrahedron", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(TET10) + fix_nodes([1, 2, 3, 5, 6, 7], 3) +
  [ND3, ("element", "TenNodeTetrahedron", 1, *range(1, 11), 1)])
# surface elements (tag 1) on a solid (tag 2) that gives the stiffness
S("SurfaceLoad", 3,
  brick_nodes() + fix_nodes([1, 2, 3, 4], 3) +
  [ND3, ("element", "SurfaceLoad", 1, 5, 6, 7, 8, 1.0),
   ("element", "stdBrick", 2, 1, 2, 3, 4, 5, 6, 7, 8, 1)])
S("TriSurfaceLoad", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(TET4) + fix_nodes([1, 2, 3], 3) +
  [ND3, ("element", "TriSurfaceLoad", 1, 2, 3, 4, 1.0),
   ("element", "FourNodeTetrahedron", 2, 1, 2, 3, 4, 1)])
S("LysmerTriangle", 3,
  [("model", "basic", "-ndm", 3, "-ndf", 3)] + nodes3(TET4) + fix_nodes([1, 2, 3], 3) +
  [ND3, ("element", "LysmerTriangle", 1, 2, 3, 4, 2.0, 1000.0, 500.0),
   ("element", "FourNodeTetrahedron", 2, 1, 2, 3, 4, 1)],
  no_python=NOT_IN_PY)
S("ShellMITC4", 3, shell_nodes() + [SHSEC, ("element", "ShellMITC4", 1, 1, 2, 3, 4, 1)])
S("ShellDKGQ", 3, shell_nodes() + [SHSEC, ("element", "ShellDKGQ", 1, 1, 2, 3, 4, 1)])
S("ShellNLDKGQ", 3, shell_nodes() + [SHSEC, ("element", "ShellNLDKGQ", 1, 1, 2, 3, 4, 1)])
S("ASDShellQ4", 3, shell_nodes() + [SHSEC, ("element", "ASDShellQ4", 1, 1, 2, 3, 4, 1)])
S("ShellDKGT", 3, tri_nodes() + [SHSEC, ("element", "ShellDKGT", 1, 1, 2, 3, 1)])
S("ShellMITC4Thermal", 3, shell_nodes() + [SHSEC, ("element", "ShellMITC4Thermal", 1, 1, 2, 3, 4, 1)])
S("ShellNLDKGQThermal", 3, shell_nodes() + [SHSEC, ("element", "ShellNLDKGQThermal", 1, 1, 2, 3, 4, 1)])
S("ShellNLDKGTThermal", 3, tri_nodes() + [SHSEC, ("element", "ShellNLDKGTThermal", 1, 1, 2, 3, 1)],
  no_tcl="builds, but analyze returns -3 in every Tcl run (the residual becomes inf after the first "
         "iteration) while the same model converges in Python: not diagnosed")


def iga(kind):
    # one bi-quadratic NURBS element on a 1 x 1 plate, 3 x 3 control points (u fastest);
    # patch tag 0, so the shell element is tag 1. The material's rho must be > 0:
    # IGASurfacePatch divides by sum(thickness * rho), a NaN stiffness when rho = 0
    pts = []
    for j in range(3):
        for i in range(3):
            pts += [0.5 * i, 0.5 * j, 0.0, 1.0]
    return [("model", "basic", "-ndm", 3, "-ndf", 3),
            ("nDMaterial", "ElasticIsotropic", 2, E, NU, 7.85), ("nDMaterial", "PlaneStress", 1, 2),
            ("IGA", "Patch", 0, 1, 2, 2, 3, 3,
             "-type", kind, "-nonLinearGeometry", 0,
             "-planeStressMatTags", 1, "-gFact", 0.0, 0.0, 0.0,
             "-theta", 0.0, "-thickness", 0.05,
             "-uKnot", 0.0, 0.0, 0.0, 1.0, 1.0, 1.0,
             "-vKnot", 0.0, 0.0, 0.0, 1.0, 1.0, 1.0,
             "-controlPts", *pts)] + fix_nodes([1, 2, 3, 4, 5, 6], 3)


IGA_ONCE = "a second IGA Patch after wipe crashes Tcl (IGASurfacePatch::setDomain)"
S("IGAKLShell", 3, iga("KLShell"), tcl_once=IGA_ONCE)
# a bending strip has no membrane stiffness: x, y of the free control points are fixed
S("IGAKLShell_BendingStrip", 3, iga("KLShell_BendingStrip") + fix_nodes([7, 8, 9], 3, [1, 1, 0]),
  tcl_once=IGA_ONCE)
# the patch itself is an element (tag 0) that hands a load to its shells
S("IGASurfacePatch", 3, iga("KLShell"), ele=0, tcl_once=IGA_ONCE)

# ================================================================ classes without loads
S("Truss", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 2), ("node", 1, 0.0, 0.0), ("node", 2, 2.0, 0.0),
   ("fix", 1, 1, 1), ("fix", 2, 0, 1), ("uniaxialMaterial", "Elastic", 1, E),
   ("element", "truss", 1, 1, 2, A, 1)])
S("CorotTruss", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 2), ("node", 1, 0.0, 0.0), ("node", 2, 2.0, 0.0),
   ("fix", 1, 1, 1), ("fix", 2, 0, 1), ("uniaxialMaterial", "Elastic", 1, E),
   ("element", "corotTruss", 1, 1, 2, A, 1)])
S("ZeroLength", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 2), ("node", 1, 0.0, 0.0), ("node", 2, 0.0, 0.0),
   ("fix", 1, 1, 1), ("uniaxialMaterial", "Elastic", 1, E),
   ("element", "zeroLength", 1, 1, 2, "-mat", 1, 1, "-dir", 1, 2)])
S("TwoNodeLink", 3,
  frame3d(L=1.0) + [("uniaxialMaterial", "Elastic", 1, E),
                    ("element", "twoNodeLink", 1, 1, 2, "-mat", 1, 1, 1, 1, 1, 1, "-dir", 1, 2, 3, 4, 5, 6)])
# length 0.1: with coincident nodes and no -orient the process crashes (both front ends)
S("ElastomericBearingPlasticity2d", 2,
  [("model", "basic", "-ndm", 2, "-ndf", 3), ("node", 1, 0.0, 0.0), ("node", 2, 0.0, 0.1),
   ("fix", 1, 1, 1, 1), ("uniaxialMaterial", "Elastic", 1, E), ("uniaxialMaterial", "Elastic", 2, E),
   ("element", "elastomericBearingPlasticity", 1, 1, 2, 1.0e4, 100.0, 0.01, 0.0, 1.0, "-P", 1, "-Mz", 2)])
S("GradientInelasticBeamColumn2d", 2,
  frame2d() + [T2, SEC2, BI, ("element", "gradientInelasticBeamColumn", 1, 1, 2, 1, 1, 0.5)],
  tcl_steps=frame2d() + [T2, SEC2, ("element", "gradientInelasticBeamColumn", 1, 1, 2, 5, 1, 1, 1, 0.1, 0.1, 0.5, 1)])
S("BeamGT", 2,
  frame2d() + [("uniaxialMaterial", "Elastic", 1, E * A), ("uniaxialMaterial", "Elastic", 2, E * I * 10),
               ("uniaxialMaterial", "Elastic", 3, G * A),
               ("element", "BeamGT", 1, 1, 2, 1, 2, 3, 0.2, 0.2, 0.2, 30.0e3)])
S("ElasticTubularJoint", 2,
  frame2d(L=0.5) + [("element", "ElasticTubularJoint", 1, 1, 2, 0.2, 45.0, E, 0.5, 0.02, 0.0)])


# the class tag each model's element must have (getEleClassTags): measured on fca0fd7f,
# each checked against its ELE_TAG_ define (classTags.h, or the class's own source for
# the sensitivity elements and ElasticTubularJoint). A model that builds another class
# (Tcl's dispBeamColumnNL and forceBeamColumnCBDI at ndm 3 make a ForceBeamColumn3d, 74)
# would test the wrong element.
CLASS_TAGS = {
    'ASDShellQ4': 203, 'AxEqDispBeamColumn2d': 178, 'BBarBrickUP': 51, 'BBarFourNodeQuadUP': 50,
    'BbarBrick': 57, 'BbarBrickWithSensitivity': 1984587234, 'BeamGT': 214, 'Brick': 56, 'BrickUP': 46,
    'CatenaryCable': 169, 'ComponentElement2d': 195, 'ComponentElement3d': 195195,
    'ConstantPressureVolumeQuad': 60, 'CorotTruss': 14, 'CurvedPipe': 270, 'DispBeamColumn2d': 62,
    'DispBeamColumn2dInt': 79, 'DispBeamColumn2dThermal': 128, 'DispBeamColumn2dWithSensitivity': 102030,
    'DispBeamColumn3d': 64, 'DispBeamColumn3dThermal': 170, 'DispBeamColumn3dWithSensitivity': 1110000,
    'DispBeamColumnAsym3d': 642, 'DispBeamColumnNL2d': 621, 'DispBeamColumnNL3d': 640,
    'DispBeamColumnWarping3d': 641, 'EightNodeQuad': 208, 'ElasticBeam2d': 3, 'ElasticBeam3d': 5,
    'ElasticBeamWarping3d': 5001, 'ElasticForceBeamColumn2d': 75, 'ElasticForceBeamColumn3d': 76,
    'ElasticForceBeamColumnWarping2d': 751, 'ElasticTimoshenkoBeam2d': 145, 'ElasticTimoshenkoBeam3d': 146,
    'ElasticTubularJoint': 2519, 'ElastomericBearingPlasticity2d': 85, 'EnhancedQuad': 59,
    'ForceBeamColumn2d': 73, 'ForceBeamColumn2dThermal': 171, 'ForceBeamColumn3d': 74,
    'ForceBeamColumn3dThermal': 172, 'ForceBeamColumnCBDI2d': 77, 'ForceBeamColumnCBDI3d': 78,
    'ForceBeamColumnWarping2d': 731, 'FourNodeQuad': 31, 'FourNodeQuad3d': 32, 'FourNodeQuadUP': 40,
    'FourNodeQuadWithSensitivity': 100000011, 'FourNodeTetrahedron': 179, 'GradientInelasticBeamColumn2d': 192,
    'IGAKLShell': 253, 'IGAKLShell_BendingStrip': 254,
    'IGASurfacePatch': 1,       # a Subdomain: ELE_TAG_Subdomain (ELE_TAG_IGASurfacePatch, 251, is unused)
    'LysmerTriangle': 185, 'MixedBeamColumn2d': 30766,
    'MixedBeamColumn3d': 30765, 'MixedBeamColumnAsym3d': 30767, 'ModElasticBeam2d': 4, 'ModElasticBeam3d': 41234,
    'NineFourNodeQuadUP': 47, 'NineNodeQuad': 207, 'Pipe': 269, 'SSPbrick': 121, 'SSPbrickUP': 122,
    'SSPquad': 119, 'SSPquadUP': 120, 'ShellDKGQ': 156, 'ShellDKGT': 167, 'ShellMITC4': 53,
    'ShellMITC4Thermal': 173, 'ShellNLDKGQ': 157, 'ShellNLDKGQThermal': 174, 'ShellNLDKGTThermal': 268,
    'SixNodeTri': 209, 'SurfaceLoad': 116, 'TenNodeTetrahedron': 256, 'TimoshenkoBeamColumn2d': 63,
    'TimoshenkoBeamColumn3d': 631, 'Tri31': 33, 'TriSurfaceLoad': 180, 'Truss': 12,
    'TwentyEightNodeBrickUP': 48, 'Twenty_Node_Brick': 49, 'TwoNodeLink': 86, 'ZeroLength': 19,
}
