try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# FRPConfinedConcrete02 never reset its trial history (loading flag, cycle
# counts, plastic strain, ultimate flag, reference points ...) at the start of
# a trial, and several trial paths wrote the committed strain, stress and
# reference point directly. A trial on the other side flipped the loading
# flag, so the converged trial was taken as the start of a reloading branch; a
# trial past the ultimate strain set the ultimate flag, so every later step
# had zero stress. Every trial now starts with revertToLastCommit, the
# committed values are written only by commitState, and the constructors
# commit a complete initial state.
#
# The check: a committed cyclic strain path gives the same stress and tangent
# at every step with and without rejected trials before each step (an
# overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# strain).

MATERIALS = [
   ([-30.0, 28000.0, -0.002, 3.0, 2800.0, 1], 0.003),
   ([-30.0, 28000.0, -0.002, '-JacketC', 0.5, 230000.0, 0.015, 150.0, 3.0, 2800.0, 1], 0.006),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('FRPConfinedConcrete02', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      d = e - committed
      if rejected == 'far':
         trials = (3.0 * max(abs(x) for x in strains), -3.0 * max(abs(x) for x in strains), committed)
      elif rejected is not None:
         trials = (committed + rejected * d, committed - 0.5 * d)
      else:
         trials = ()
      for r in trials:
         ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
   ops.wipe()
   return out


@pytest.mark.parametrize('rejected', [1.2, 1.5, 'far'])
@pytest.mark.parametrize('params,amp', MATERIALS)
def test_rejected_trials_leave_no_trace(params, amp, rejected):
   strains = _path(amp)
   plain = _run(params, strains)
   tried = _run(params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   assert scale > 0.0
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
