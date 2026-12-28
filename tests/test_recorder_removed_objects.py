import os
import subprocess
import sys

import pytest

# A node or element removed while a recorder watches it: the recorders kept
# the address of the node or of the element's response, nothing told them,
# and the next step read freed memory (the program ended with an access
# violation). The Domain now tells every recorder which node or element it
# removes; Node, EnvelopeNode, Element and EnvelopeElement recorders write
# "nan" for it from then on, keep the columns of the others where they were,
# and keep the envelope measured before the removal.
#
# The check: a truss chain 1-2-3-4 (node 1 fixed, a load at node 3); element
# 3 and node 4 form a free end that carries no force, so removing them after
# step 2 changes nothing for nodes 2-3 and elements 1-2. A run with the
# removal is compared with the same run without it.

CHILD = r'''
import sys
try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
folder, remove = sys.argv[1], sys.argv[2] == 'remove'
ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 2)
for i in range(4):
   ops.node(i + 1, 1000.0 * i, 0.0)
ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1); ops.fix(4, 0, 1)
ops.uniaxialMaterial('Elastic', 1, 200.0)
for e in range(3):
   ops.element('Truss', e + 1, e + 1, e + 2, 100.0, 1)
ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 10.0, 0.0)
ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
ops.recorder('Node', '-file', folder + '/node.out', '-node', 2, 3, 4, '-dof', 1, 'disp')
ops.recorder('Element', '-file', folder + '/ele.out', '-ele', 1, 2, 3, 'axialForce')
ops.recorder('EnvelopeNode', '-file', folder + '/envnode.out', '-node', 2, 4, '-dof', 1, 'disp')
ops.recorder('EnvelopeElement', '-file', folder + '/envele.out', '-ele', 1, 3, 'axialForce')
for step in range(6):
   if step == 2 and remove:
      ops.remove('element', 3)
      ops.remove('node', 4)
   assert ops.analyze(1) == 0
ops.wipe()
print('REACHED-END')
'''


def _run(folder, remove):
   os.makedirs(folder, exist_ok=True)
   p = subprocess.run([sys.executable, '-c', CHILD, folder, 'remove' if remove else 'keep'],
                      capture_output=True, text=True, timeout=120)
   assert 'REACHED-END' in p.stdout, (p.returncode, p.stdout[-1000:], p.stderr[-1000:])
   rows = {}
   for name in ('node', 'ele', 'envnode', 'envele'):
      with open(os.path.join(folder, name + '.out')) as f:
         rows[name] = [line.split() for line in f if line.strip()]
   return rows


def test_removed_node_and_element_give_nan_and_leave_the_rest(tmp_path):
   keep = _run(str(tmp_path / 'keep'), False)
   gone = _run(str(tmp_path / 'gone'), True)
   # Node recorder: nodes 2, 3, 4; node 4 removed before step 3 (row index 2)
   assert len(gone['node']) == len(keep['node']) == 6
   for r, (a, b) in enumerate(zip(keep['node'], gone['node'])):
      assert a[:2] == b[:2], r
      assert b[2] == (a[2] if r < 2 else 'nan'), (r, b)
   # Element recorder: elements 1, 2, 3; element 3 removed before step 3
   for r, (a, b) in enumerate(zip(keep['ele'], gone['ele'])):
      assert a[:2] == b[:2], r
      assert b[2] == (a[2] if r < 2 else 'nan'), (r, b)
   # envelope of node 4: the envelope of its first two steps
   n4 = [float(row[2]) for row in keep['node'][:2]]
   env = gone['envnode']
   assert env[0][0] == keep['envnode'][0][0] and env[1][0] == keep['envnode'][1][0]
   assert float(env[0][1]) == min(n4) and float(env[1][1]) == max(n4) and float(env[2][1]) == max(abs(x) for x in n4)
   # envelope of element 3 (no force at a free end): values from before the removal, not nan
   assert all(row[1] != 'nan' for row in gone['envele'])
