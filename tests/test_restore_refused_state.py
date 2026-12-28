"""A restore whose element cannot take its state fails.

Domain::recvSelf updates every element after it has received it and dropped
the answer: a material that refused the restored state left the element
without force, and the restore said it had succeeded.

The check: a truss whose node is moved to 0.01 before the model is saved. At
the restore its Bouc-Wen material looks for its hardening variable z, the root
of z - r (1 - z) with r = 5 the strain in yield strains. With 50 iterations it
finds it and the force is the closed form; with one it cannot, and the restore
must say so.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


@pytest.mark.parametrize('fresh', [False, True], ids=['into_the_same_model', 'into_a_new_model'])
@pytest.mark.parametrize('iterations', [1, 50])
def test_a_restored_element_that_refuses_its_state(iterations, fresh, tmp_path):
   def start():
      ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   start(); ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   E, fy, alpha, moved = 1000.0, 2.0, 0.02, 0.01
   ops.uniaxialMaterial('BoucWenOriginal', 1, E, fy, alpha, 0.0, 2.0, 1.0, 0.5, 0.5, 1e-12, iterations)
   ops.element('truss', 1, 1, 2, 1.0, 1); ops.setNodeDisp(2, 1, moved, '-commit')
   ops.database('File', str(tmp_path/'state')); ops.save(1)
   if fresh:
      start(); ops.database('File', str(tmp_path/'state'))
   if iterations == 1:
      with pytest.raises(Exception):
         ops.restore(1)
   else:
      ops.restore(1)
      r = moved*E/fy
      z = r/(1.0 + r)
      assert ops.basicForce(1)[0] == pytest.approx((1.0 - alpha)*fy*z + alpha*E*moved, rel=1e-9)
   ops.wipe()
