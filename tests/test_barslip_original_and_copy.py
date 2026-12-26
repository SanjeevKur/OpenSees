"""BarSlip without its last two words is one material, in the tester and in a model.

What was right: every element, in Tcl and in Python: Damage1, with the unit told
by the size of fc.

The constructor that has no damage and no unit said Damage1 too, but left the
strength degradation of the general rule (gammaF 0.7, 0.3, 0.5, 0.1) in place.
getCopy(), which gives every element its material, uses the other constructor,
which sets them to zero. Only testUniaxialMaterial works with the original: from
the first reversal on it gave another stress, 1/8 of it at first.
"""

import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops


ARGUMENTS = {
   'MPa': (30.0, 420.0, 2.0e5, 600.0, 2000.0, 20.0, 500.0, 4, 400.0, 500.0),
   'psi': (4000.0, 60000.0, 2.9e7, 90000.0, 3.0e5, 0.875, 20.0, 4, 16.0, 20.0),
}
AMPLITUDE = {'MPa': 1.0, 'psi': 0.04}


def _path(amplitude, n=20):
   path = [0.0]
   for peak in (0.3, -0.3, 0.6, -0.6, 1.0, -1.0, 0.5, -0.8, 1.4, 0.0, -1.4, 0.2):
      start = path[-1]
      path += [start + (peak*amplitude - start)*i/n for i in range(1, n + 1)]
   return path[1:]


def _response(unit, *words, copies=0):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('BarSlip', 1, *ARGUMENTS[unit], 'strong', 'beamtop', *words)
   for i in range(copies):
      ops.uniaxialMaterial('Parallel', 2 + i, 1 + i)
   ops.testUniaxialMaterial(1 + copies)
   response = []
   for strain in _path(AMPLITUDE[unit]):
      ops.setStrain(strain)
      response += [ops.getStress(), ops.getTangent()]
   return response


@pytest.mark.parametrize('unit', ARGUMENTS)
def test_the_original_is_what_an_element_gets(unit):
   original = _response(unit)
   assert max(map(abs, original)) > 0.0
   assert original == _response(unit, copies=1) == _response(unit, copies=2)


@pytest.mark.parametrize('unit', ARGUMENTS)
def test_without_the_words_it_is_damage1_in_the_unit_fc_tells(unit):
   assert _response(unit) == _response(unit, 'Damage1', unit)


@pytest.mark.parametrize('unit', ARGUMENTS)
@pytest.mark.parametrize('damage', ['Damage1', 'Damage2', 'NoDamage'])
def test_with_the_words_original_and_copy_agree_as_before(unit, damage):
   assert _response(unit, damage, unit) == _response(unit, damage, unit, copies=1)
