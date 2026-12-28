"""Asking a node for eigenvectors that were not computed does not end the program.

Node::getEigenvectors() called exit(0): a Node recorder of eigenvectors without
an eigen analysis, or nodeEigenvector, ended the program with the exit code of
success. The node returns an empty matrix now, and the callers check its size.
"""

import os
import subprocess
import sys

import pytest


@pytest.mark.parametrize('case', ['eigen', 'eigen 1', 'nodeEigenvector'])
def test_the_program_goes_on(case, tmp_path):
   child = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'eigenvectors_not_computed_child.py')
   p = subprocess.run([sys.executable, child, case, str(tmp_path)], capture_output=True, text=True, timeout=120)
   assert p.returncode == 0, p.stderr[-500:]
   assert 'reached the end, 0.300000' in p.stdout, p.stdout[-500:] + p.stderr[-500:]
   if case == 'nodeEigenvector':
      assert 'refused' in p.stdout
