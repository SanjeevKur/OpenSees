import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# The time-dependent concretes' revertToStart (the reset command) set only
# the committed stress, strain and tangent: the total, creep, shrinkage and
# mechanical strains, the crack flags, the stress and time of first loading,
# the cracked slope and the creep history of the analysis before all stayed,
# and with creep on the history was counted from 1. An analysis repeated
# after a reset differed from the first by 29 % (TDConcrete, creep off), 35 %
# (creep on), 14 % to 109 % (MC10, MC10NL), 31 % to 35 % (NL), and for EXP
# 29 % (off) and 0.4 % (on). The constructor and revertToStart now set the
# state of a new material through one function (setStartState), which also
# sets what the constructor left unset (the trial ecmin, ecmax and dept, the
# committed crack flag, phi_i).
#
# The check: a truss of each material, 30 steps of a cyclic strain path
# from day 100 with creep off and on, then reset, setTime(100) and the same
# 30 steps again: the second run gives the first run's forces.

MATERIALS = {
   'TDConcrete': ['TDConcrete', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6, 10.0, -28.0],
   'TDConcreteEXP': ['TDConcreteEXP', 1, -30.0, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 15.0, 0.6, 10.0,
                     -28.0],
   'TDConcreteNL': ['TDConcreteNL', 1, -30.0, -6.0, -0.004, 3.0, 25000.0, 0.4, -21.0, -600e-6, 35.0, 28.0, 2.0, 0.6,
                    10.0, -28.0],
   'TDConcreteMC10': ['TDConcreteMC10', 1, -30.0, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0, -4.0e-4, 500.0, 0.8,
                      1.0, 3.0, 600.0, -28.0, 0.0],
   'TDConcreteMC10NL': ['TDConcreteMC10NL', 1, -30.0, -6.0, -0.004, 3.0, 31000.0, 26000.0, 0.4, -21.0, -6.0e-5, 1.0,
                        -4.0e-4, 500.0, 0.8, 1.0, 3.0, 600.0, -28.0, 0.0],
}
BASE = (1, 2, 3, 2, 0, -2, -3, -2, 0, 2, 4, 5, 4, 2, 0, -2, -4, -5, -4, -2, 0, 2, 4, 6, 5, 3, 0, -3, -5, -6)
PATH = [0.0] + [3e-4 * v / 6.0 for v in BASE]


@pytest.mark.parametrize('creep', [0, 1])
@pytest.mark.parametrize('name', sorted(MATERIALS))
def test_an_analysis_after_reset_repeats_the_first(name, creep):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 1.0); ops.fix(1, 1)
   ops.uniaxialMaterial(*MATERIALS[name])
   ops.element('truss', 1, 1, 2, 1.0, 1)
   ops.timeSeries('Path', 1, '-dt', 1.0, '-values', *PATH, '-startTime', 100.0)
   ops.pattern('Plain', 1, 1); ops.sp(2, 1, 1.0)
   ops.setCreep(creep)
   ops.constraints('Transformation'); ops.numberer('Plain'); ops.system('UmfPack')
   ops.test('NormDispIncr', 1e-14, 50); ops.algorithm('Newton'); ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   runs = []
   for r in range(2):
      if r == 1:
         ops.reset()
      ops.setTime(100.0)
      out = []
      for k in range(len(BASE)):
         assert ops.analyze(1) == 0
         out.append(ops.basicForce(1)[0])
      runs.append(out)
   ops.wipe()
   peak = max(abs(v) for v in runs[0])
   assert max(abs(a - b) for a, b in zip(*runs)) <= 1e-12 * peak
