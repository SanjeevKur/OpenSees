try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# AxialSpHD chose its branch from the previous TRIAL's stage, not the
# committed one, and kept its reversal points (uc0, ur1-ur7, fr1-fr7) and the
# hardening values stp, uch, fch (set by trials, read by later trials) with
# no committed copy, so the converged force depended on the iterations. The
# stage and those values now start every trial from their committed values.
#
# The check: a committed cyclic deformation path (through tensile yield and
# hardening, compressive yield and reversals) gives the same force and
# stiffness at every step with and without rejected trials before each step
# (an overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# deformation).

# tag, sce, fty, fcy, bte, bty, bth, bcy, fcr, ath
MATERIALS = [
   ([1000.0, 1.0, -50.0, 0.1, 0.01, 0.05, 0.5, -10.0, 2.0], 0.1),
   ([2000.0, 2.0, -80.0, 0.2, 0.02, 0.1, 0.4, -20.0, 3.0], 0.1),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('AxialSpHD', 1, *params)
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
      committed = e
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
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
