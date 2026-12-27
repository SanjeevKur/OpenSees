try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# system SparseSYM <ordering>: the symmetric sparse profile solver, ordering
# 1 minimum degree (the default), 2 nested dissection, 3 reverse Cuthill-McKee;
# 0 (or any other value) keeps the equation order as one profile block and
# skips the post ordering, so it was never affected and is checked as a control.
#
# With orderings 1, 2 and 3 the post ordering (newordr.c) could corrupt memory
# and end the program in two cases:
# - every equation a block of its own (one equation with any ordering; a chain
#   of an odd number of equations with minimum degree): the list of block
#   beginnings had no negative entry after the last one, and the count read
#   past the end;
# - a model of several independent parts: the elimination tree had one root
#   per part, but only the last equation was made the root; the others kept
#   parent -1, which was used as an index.
#
# A part without stiffness makes the matrix singular. The first diagonal entry of
# a block was not checked, and the analysis returned 0 with displacements that
# are not numbers (nan), also with ordering 0.
#
# The checks compare the displacements with closed forms (chains of trusses)
# or with BandSPD (frames), for every ordering, over three load steps.

ORDERINGS = [None, 0, 1, 2, 3]
K = 100.0       # each truss: E A / L


def _system(ordering):
   if ordering is None:
      ops.system('SparseSYM')
   else:
      ops.system('SparseSYM', ordering)


def _analyze(numberer, system, steps=3):
   ops.constraints('Plain')
   ops.numberer(numberer)
   system()
   ops.test('NormDispIncr', 1.0e-12, 5, 0)
   ops.algorithm('Linear')
   ops.integrator('LoadControl', 1.0 / steps)
   ops.analysis('Static')
   for _ in range(steps):
      assert ops.analyze(1) == 0


def _chains(lengths, loads):
   """Separate chains of trusses along x, each fixed at its first node and
   loaded at its last; returns, per chain, its node tags."""
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('Elastic', 1, K)
   tag, ele, chains = 0, 0, []
   for n in lengths:
      first = tag + 1
      for i in range(n + 1):
         tag += 1
         ops.node(tag, float(i))
      ops.fix(first, 1)
      for i in range(n):
         ele += 1
         ops.element('Truss', ele, first + i, first + i + 1, 1.0, 1)
      chains.append(list(range(first, tag + 1)))
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for nodes, F in zip(chains, loads):
      ops.load(nodes[-1], F)
   return chains


@pytest.mark.parametrize('ordering', ORDERINGS, ids=lambda o: 'ordering-default' if o is None else f'ordering{o}')
@pytest.mark.parametrize('numberer', ['RCM', 'Plain'])
@pytest.mark.parametrize('n', list(range(1, 13)) + [25, 26])
def test_a_chain_of_any_length(n, numberer, ordering):
   for _ in range(2):      # a second analysis in the same process
      (nodes,) = _chains([n], [1.0])
      _analyze(numberer, lambda: _system(ordering))
      for i, tag in enumerate(nodes):
         assert ops.nodeDisp(tag, 1) == pytest.approx(i * 1.0 / K, rel=1e-12, abs=1e-15)
      ops.wipe()


@pytest.mark.parametrize('ordering', ORDERINGS, ids=lambda o: 'ordering-default' if o is None else f'ordering{o}')
@pytest.mark.parametrize('lengths', [(1, 1), (2, 2), (3, 2), (2, 3), (5, 3), (1, 4, 2)],
                         ids=lambda l: 'parts-' + '-'.join(str(x) for x in l))
def test_a_model_of_several_independent_parts(lengths, ordering):
   loads = [1.0 + i for i in range(len(lengths))]
   chains = _chains(lengths, loads)
   _analyze('RCM', lambda: _system(ordering))
   for nodes, F in zip(chains, loads):
      for i, tag in enumerate(nodes):
         assert ops.nodeDisp(tag, 1) == pytest.approx(i * F / K, rel=1e-12, abs=1e-15)
   ops.wipe()


@pytest.mark.parametrize('ordering', ORDERINGS, ids=lambda o: 'ordering-default' if o is None else f'ordering{o}')
@pytest.mark.parametrize('free', [1, 2, 3, 4])
def test_a_part_without_stiffness_is_an_error(free, ordering):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.uniaxialMaterial('Elastic', 1, K)
   ops.node(9, 0.0)
   ops.fix(9, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for tag in (1, 2, 3, 4):
      ops.node(tag, 0.0)
      if tag != free:
         ops.element('zeroLength', tag, 9, tag, '-mat', 1, '-dir', 1)
         ops.load(tag, 1.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   _system(ordering)
   ops.algorithm('Linear')
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   assert ops.analyze(1) != 0
   ops.wipe()


def _frame(bays, storeys, system):
   ops.wipe()
   ops.model('basic', '-ndm', 2, '-ndf', 3)
   ops.geomTransf('Linear', 1)
   tag = lambda i, j: 1 + i + (bays + 1) * j
   for j in range(storeys + 1):
      for i in range(bays + 1):
         ops.node(tag(i, j), 4.0 * i, 3.0 * j)
         if j == 0:
            ops.fix(tag(i, j), 1, 1, 1)
   ele = 0
   for j in range(storeys):
      for i in range(bays + 1):
         ele += 1
         ops.element('elasticBeamColumn', ele, tag(i, j), tag(i, j + 1), 0.1, 2.0e8, 1.0e-3, 1)
      for i in range(bays):
         ele += 1
         ops.element('elasticBeamColumn', ele, tag(i, j + 1), tag(i + 1, j + 1), 0.1, 2.0e8, 1.0e-3, 1)
   ops.timeSeries('Linear', 1)
   ops.pattern('Plain', 1, 1)
   for j in range(1, storeys + 1):
      ops.load(tag(0, j), 10.0 * j, -5.0, 0.0)
   _analyze('RCM', system)
   u = [ops.nodeDisp(t) for t in ops.getNodeTags()]
   ops.wipe()
   return u


@pytest.mark.parametrize('ordering', ORDERINGS, ids=lambda o: 'ordering-default' if o is None else f'ordering{o}')
@pytest.mark.parametrize('size', [(1, 1), (2, 1), (2, 3), (3, 4), (5, 6)], ids=lambda s: f'{s[0]}x{s[1]}')
def test_frames_equal_band_spd(size, ordering):
   reference = _frame(*size, lambda: ops.system('BandSPD'))
   result = _frame(*size, lambda: _system(ordering))
   scale = max(abs(x) for node in reference for x in node)
   for a, b in zip(result, reference):
      for x, y in zip(a, b):
         assert abs(x - y) <= 1.0e-12 * scale
