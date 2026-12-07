"""Make tests/data/element_load_refused_store: a saved model whose element 1 has a
load it cannot take (the store test_element_load_refused.py restores).

The point load was defined on an elasticBeamColumn 1, which was then removed and
replaced by an ElasticTimoshenkoBeam 1 (it takes only uniform loads). Pattern 2
holds a supported tip load; node 2 has a mass (for the transient case). This needs
a build where `remove element` keeps the element's loads, that is one before the
fix that removes them with it: since that fix, removing an element removes its
loads, and no script can make this model any more. The store was made with
OpenSeesPy 3.8.0 built without that fix:

    python make_element_load_refused_store.py <out directory>

and the files written there (element_load_refused_store.*) copied beside this
script, in element_load_refused_store/.
"""

import pathlib
import sys

import openseespy.opensees as ops

E, A, I, G = 200.0e6, 0.02, 4.0e-4, 8.0e7
L, P = 4.0, -10.0

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 3)
ops.node(1, 0.0, 0.0)
ops.node(2, L, 0.0)
ops.node(3, L, 0.0)
ops.fix(1, 1, 1, 1)
ops.fix(3, 1, 1, 1)
ops.mass(2, 1.0, 1.0, 1.0)
ops.geomTransf("Linear", 1)
ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
ops.uniaxialMaterial("Elastic", 1, 1.0e3)
ops.element("zeroLength", 2, 2, 3, "-mat", 1, "-dir", 2)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.eleLoad("-ele", 1, "-type", "-beamPoint", P, 0.5)
ops.pattern("Plain", 2, 1)
ops.load(2, 0.0, P, 0.0)
ops.remove("element", 1)
if ops.getEleLoadTags(1) == []:
    raise SystemExit("this build removes an element's loads with it: use one before that fix")
ops.element("ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, I, A, 1)
ops.database("File", str(out / "element_load_refused_store"))
ops.save(1)
print("saved in", out)
