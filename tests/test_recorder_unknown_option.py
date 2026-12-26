import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The Node, EnvelopeNode, Element and EnvelopeElement recorder commands passed
# over an option they did not know. '-nodes 2' (for '-node 2') left the node
# list empty, so every node was recorded; '-eles 1' was taken as the response
# words. Response words never begin with '-', so such a word is now refused.


def _model():
   ops.wipe(); ops.model('basic', '-ndm', 2, '-ndf', 2)
   ops.node(1, 0.0, 0.0); ops.node(2, 1000.0, 0.0); ops.node(3, 2000.0, 0.0)
   ops.fix(1, 1, 1); ops.fix(2, 0, 1); ops.fix(3, 0, 1)
   ops.uniaxialMaterial('Elastic', 1, 200.0)
   ops.element('Truss', 1, 1, 2, 100.0, 1); ops.element('Truss', 2, 2, 3, 100.0, 1)
   ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1); ops.load(3, 10.0, 0.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
   ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')


@pytest.mark.parametrize('kind, args', [
   ('Node', ('-nodes', 2, '-dof', 1, 'disp')),
   ('EnvelopeNode', ('-nodes', 2, '-dof', 1, 'disp')),
   ('Element', ('-eles', 1, 'axialForce')),
   ('EnvelopeElement', ('-eles', 1, 'axialForce')),
])
def test_an_unknown_option_is_refused(kind, args, tmp_path):
   _model()
   with pytest.raises(Exception):
      ops.recorder(kind, '-file', str(tmp_path / 'x.out'), *args)
   ops.wipe()


def test_the_known_options_still_work(tmp_path):
   # truss chain, EA/L = 20 per element: N = 10, u2 = 0.5, u3 = 1.0
   _model()
   fn, fe = str(tmp_path / 'n.out'), str(tmp_path / 'e.out')
   ops.recorder('Node', '-file', fn, '-time', '-node', 2, 3, '-dof', 1, 'disp')
   ops.recorder('Element', '-file', fe, '-ele', 1, 2, 'axialForce')
   assert ops.analyze(1) == 0
   ops.wipe()
   assert [float(v) for v in open(fn).read().split()] == pytest.approx([1.0, 0.5, 1.0], rel=1e-12)
   assert [float(v) for v in open(fe).read().split()] == pytest.approx([10.0, 10.0], rel=1e-12)
