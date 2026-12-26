import pytest

try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops

# timeSeries Path accepted -useLast with every form, but the -time -values and
# -fileTime -filePath forms dropped it: their PathTimeSeries was made without
# it, so after the last point the factor was 0 although the user had asked for
# the last value. Only the -dt forms and the -file form honoured it. The
# parser now passes it to every form.
#
# The check: a spring k = 1 under a load of 1 scaled by the series, analysed
# to t = 1.5, past the series' last point (t = 1, value 2): the displacement is
# the factor. With -useLast it must be 2, without it 0.


def _factor_after_end(series_args, tmp_path):
   ops.wipe(); ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0); ops.node(2, 0.0); ops.fix(1, 1)
   ops.uniaxialMaterial('Elastic', 1, 1.0)
   ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
   ops.timeSeries('Path', 1, *series_args)
   ops.pattern('Plain', 1, 1); ops.load(2, 1.0)
   ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral')
   ops.test('NormUnbalance', 1e-12, 5); ops.algorithm('Linear'); ops.integrator('LoadControl', 1.5)
   ops.analysis('Static')
   assert ops.analyze(1) == 0
   u = ops.nodeDisp(2, 1)
   ops.wipe()
   return u


def _forms(tmp_path):
   ft = tmp_path / 'time.txt'; ft.write_text('0.0\n1.0\n')
   fv = tmp_path / 'values.txt'; fv.write_text('0.0\n2.0\n')
   return {
      '-time -values': ['-time', 0.0, 1.0, '-values', 0.0, 2.0],
      '-fileTime -filePath': ['-fileTime', str(ft), '-filePath', str(fv)],
      '-dt -values': ['-dt', 1.0, '-values', 0.0, 2.0],
   }


@pytest.mark.parametrize('form', ['-time -values', '-fileTime -filePath', '-dt -values'])
def test_use_last_holds_the_last_value_after_the_end(form, tmp_path):
   args = _forms(tmp_path)[form]
   assert _factor_after_end(args + ['-useLast'], tmp_path) == pytest.approx(2.0, rel=1e-14)


@pytest.mark.parametrize('form', ['-time -values', '-fileTime -filePath', '-dt -values'])
def test_without_use_last_the_factor_is_zero_after_the_end(form, tmp_path):
   args = _forms(tmp_path)[form]
   assert _factor_after_end(args, tmp_path) == 0.0
