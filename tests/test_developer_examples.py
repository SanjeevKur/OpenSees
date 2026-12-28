"""The examples in DEVELOPER for those who write a library of their own.

A material, an element, an integrator, a recorder or a system can come from a
library (.dll, .so) that OpenSees loads by the name of the command. DEVELOPER
has an example of each, and in core the files of SRC they are compiled with,
copied by makeCore.tcl from the list coreList. These tests need the source tree
and g++, and are skipped without them:

- the files of coreList are complete: with them alone every example compiles,
  and so does each .cpp among them that a DLL on Windows takes in;
- the function pointers the program hands to a DLL are those the DLL expects,
  in the same order;
- the C examples do what they say. They are called as OpenSees calls them, by a
  small program that has the functions of the API they use. The oracles are
  Hooke's law, the yield stress and the mass by hand.

With OPENSEES_TCL_EXE, the OpenSees.exe to test, and g++ on Windows, the element
example also runs in the program, against its own truss.
"""

import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DEVELOPER = ROOT/'DEVELOPER'
GXX = shutil.which('g++')
TCL_EXE = os.environ.get('OPENSEES_TCL_EXE')
EXAMPLES = ['material/c/elasticPPc.c', 'material/c/elasticPlaneStressC.c', 'material/cpp/ElasticPPcpp.cpp',
            'element/c/trussC.c', 'element/cpp/Truss2D.cpp', 'integrator/Trapezoidal.cpp',
            'recorder/SumElementForcesRecorder.cpp', 'system/SkylineSPD.cpp']

pytestmark = pytest.mark.skipif(not (DEVELOPER/'coreList').is_file(), reason='needs the source tree')
needs_compiler = pytest.mark.skipif(GXX is None, reason='needs g++')


def _core_list():
   """(file of SRC, its place in core)"""
   for line in (DEVELOPER/'coreList').read_text().splitlines():
      words = line.split()
      if words:
         yield ROOT/words[0], pathlib.Path(*words[1:])/pathlib.Path(words[0]).name


def _compile(source, core, *options):
   return subprocess.run([GXX, '-std=gnu++17', '-w', '-I', str(core), *options, '-x', 'c++', str(source)],
                         capture_output=True, text=True)


@pytest.fixture(scope='module')
def core(tmp_path_factory):
   """What makeCore.tcl makes, in an empty folder."""
   folder = tmp_path_factory.mktemp('core')
   for source, place in _core_list():
      (folder/place).parent.mkdir(exist_ok=True)
      shutil.copy(source, folder/place)
   return folder


@needs_compiler
def test_every_example_compiles_with_the_listed_files(core):
   with ThreadPoolExecutor(os.cpu_count()) as pool:
      made = pool.map(lambda e: (e, _compile(DEVELOPER/e, core, '-fsyntax-only')), EXAMPLES)
   assert [(example, m.stderr[:400]) for example, m in made if m.returncode] == []


@needs_compiler
def test_the_listed_sources_need_no_other_file(core):
   # win32Functions.cpp is for Windows alone
   sources = [p for p in sorted(core.glob('*.cpp')) if p.name != 'win32Functions.cpp' or sys.platform == 'win32']
   options = ['-fsyntax-only', '-D_cdecl=__cdecl', '-D_declspec=__declspec'] if sys.platform == 'win32' else ['-fsyntax-only']
   with ThreadPoolExecutor(os.cpu_count()) as pool:
      made = pool.map(lambda s: (s.name, _compile(s, core, *options)), sources)
   assert [(name, m.stderr[:400]) for name, m in made if m.returncode] == []


def _names(text, begin, end):
   """The words between two marks that name a function, without comments."""
   text = re.sub(r'//[^\n]*|/\*.*?\*/', '', text, flags=re.S)
   start = text.index(begin) + len(begin)
   return [part.split() for part in text[start:text.index(end, start)].split(',')]


def test_the_program_hands_over_what_a_dll_expects():
   # the file that makeCore.tcl copies; the copy in core may be an older one
   given = _names((ROOT/'SRC/api/packages.cpp').read_text(encoding='latin-1'), '(funcPtr)(', ');')
   taken = _names((ROOT/'SRC/api/win32Functions.cpp').read_text(encoding='latin-1'), 'void setGlobalPointers(', ')')
   assert len(given) == len(taken)

   def plain(word):
      return re.sub(r'(PtrType|Type|Funct|Function|Pointer|Ptr)$|_|\*|&', '', re.sub('^OPS_?', '', word)).lower()

   # each function of the API by its name; the first three are objects
   for (name,), words in list(zip(given, taken))[3:]:
      expected = plain(words[-1])
      expected = re.sub('^get(numremaining)args$', r'get\1inputargs', expected)
      assert plain(name) == expected, (name, words)


# ------------------------------------------------- the C examples, called

API = r"""
#include <stdio.h>
#include <stdlib.h>
#include <elementAPI.h>
static double input[] = INPUT; static int at = 0, count = sizeof(input)/sizeof(double);
static double disp[3][2] = {{0, 0}, {0, 0}, {0, 0}}, place[3][2] = {{0, 0}, {0, 0}, {30, 40}};
extern "C" int OPS_GetNumRemainingInputArgs() { return count - at; }
extern "C" int OPS_GetIntInput(int *n, int *d) { for (int i=0; i<*n; i++) d[i] = (int)input[at++]; return 0; }
extern "C" int OPS_GetDoubleInput(int *n, double *d) { for (int i=0; i<*n; i++) d[i] = input[at++]; return 0; }
extern "C" int OPS_Error(char *text, int length) { return 0; }
// rows longer than asked for, the rest marked: nobody may touch it
static double *row(int n) { double *r = new double[n+4]; for (int i=0; i<n+4; i++) r[i] = (i<n) ? 0. : 7.; return r; }
static bool touched(double *r, int n) { for (int i=n; i<n+4; i++) if (r[i] != 7.) return true; return false; }
extern "C" int OPS_AllocateMaterial(matObj *m) {
  m->theParam = row(m->nParam); m->cState = row(m->nState); m->tState = row(m->nState); return 0; }
static matObj spring;
static void elastic(matObj *, modelState *, double *e, double *k, double *s, int *isw, int *error) {
  *error = 0; if (*isw == ISW_FORM_TANG_AND_RESID) { *k = 1000.; *s = 1000.*e[0]; } }
extern "C" int OPS_AllocateElement(eleObj *e, int *mat, int *type) {
  e->node = new int[e->nNode]; e->param = row(e->nParam); e->mats = new matObj *[1]; spring.matFunctPtr = elastic; e->mats[0] = &spring; return 0; }
extern "C" int OPS_GetNodeCrd(int *n, int *size, double *d) { d[0] = place[*n][0]; d[1] = place[*n][1]; return 0; }
extern "C" int OPS_GetNodeDisp(int *n, int *size, double *d) { d[0] = disp[*n][0]; d[1] = disp[*n][1]; return 0; }
"""


def _call(example, core, folder, values, declaration, body):
   driver = folder/'driver.cpp'
   values = '{' + ', '.join(map(str, values)) + '}'
   driver.write_text(API.replace('INPUT', values) + declaration + '\nint main() {\n' + body + '\nreturn 0; }\n')
   program = folder/'driver.exe'
   made = _compile(DEVELOPER/example, core, str(driver), '-static', '-o', str(program))
   if made.returncode:       # a system without the static libraries
      made = _compile(DEVELOPER/example, core, str(driver), '-o', str(program))
   assert made.returncode == 0, made.stderr[:1000]
   run = subprocess.run([str(program)], capture_output=True, text=True)
   assert run.returncode == 0, run.stdout + run.stderr
   return [[float(w) for w in line.split()] for line in run.stdout.splitlines()]


MATERIAL = """
extern "C" void NAME(matObj *, modelState *, double *, double *, double *, int *, int *);
static matObj m; static modelState s; static double k[9], f[3]; static int error = 0;
static void call(int isw, double *e) { NAME(&m, &s, e, k, f, &isw, &error); if (error) exit(2); }
static void ends() { printf("%d\\n", touched(m.theParam, m.nParam) || touched(m.cState, m.nState) || touched(m.tState, m.nState)); }
"""


@needs_compiler
def test_the_uniaxial_material(core, tmp_path):
   E, ey = 3000.0, 0.03
   path = [0.02, 0.05, 0.03, -0.01, -0.06, 0.0]
   out = _call('material/c/elasticPPc.c', core, tmp_path, [4, E, ey], MATERIAL.replace('NAME', 'elasticPPc'), """
  call(ISW_INIT, 0); printf("%d %d\\n", m.tag, m.matType);
  double path[] = {""" + ', '.join(map(str, path)) + """}, far = 1., *none = 0;
  for (double e : path) {
    call(ISW_FORM_TANG_AND_RESID, &far); call(ISW_REVERT, none);       // a trial given up
    call(ISW_FORM_TANG_AND_RESID, &e); printf("%.15g %.15g\\n", f[0], k[0]); call(ISW_COMMIT, none); }
  ends();""")
   assert out[0] == [4, 1]                   # its tag, and OPS_UNIAXIAL_MATERIAL_TYPE
   plastic = 0.0
   for strain, (stress, tangent) in zip(path, out[1:-1]):
      trial = E*(strain - plastic)
      right = max(-E*ey, min(E*ey, trial))
      plastic = strain - right/E
      assert stress == pytest.approx(right, abs=1e-10)
      assert tangent == (E if abs(trial) < E*ey*(1 - 1e-12) else 0.0)
   assert out[-1] == [0], 'it wrote behind its rows'


@needs_compiler
def test_the_plane_stress_material(core, tmp_path):
   E, v, strain = 2000.0, 0.3, (0.001, -0.002, 0.004)
   out = _call('material/c/elasticPlaneStressC.c', core, tmp_path, [4, E, v],
               MATERIAL.replace('NAME', 'elasticPlaneStressC'), """
  call(ISW_INIT, 0); printf("%d %d\\n", m.tag, m.matType);
  double e[] = {""" + ', '.join(map(str, strain)) + """};
  call(ISW_FORM_TANG_AND_RESID, e); printf("%.15g %.15g %.15g\\n", f[0], f[1], f[2]);
  for (int i=0; i<3; i++) printf("%.15g %.15g %.15g\\n", k[i], k[i+3], k[i+6]);
  call(ISW_COMMIT, 0); call(ISW_REVERT, 0); ends();""")
   assert out[0] == [4, 4]                   # its tag, and OPS_PLANESTRESS_TYPE
   c = E/(1 - v*v)
   D = [[c, c*v, 0], [c*v, c, 0], [0, 0, E/2/(1 + v)]]
   assert out[2:5] == [pytest.approx(row, rel=1e-13) for row in D]
   assert out[1] == pytest.approx([sum(d*e for d, e in zip(row, strain)) for row in D], rel=1e-13)
   assert out[-1] == [0]


@needs_compiler
@pytest.mark.parametrize('rho', [None, 0.2])
def test_the_truss(core, tmp_path, rho):
   """From (0, 0) to (30, 40): length 50, k = E A/L = 1000*10/50."""
   out = _call('element/c/trussC.c', core, tmp_path, [7, 1, 2, 10.0, 3] + ([rho] if rho else []), """
extern "C" void trussC(eleObj *, modelState *, double *, double *, int *, int *);
static eleObj t; static modelState s; static double k[16], f[4]; static int error = 0;
static void call(int isw) { trussC(&t, &s, k, f, &isw, &error); if (error) exit(2); }
""", """
  call(ISW_INIT); printf("%d %d %d\\n", t.tag, t.node[0], t.node[1]);
  disp[2][0] = 0.1; call(ISW_FORM_TANG_AND_RESID); printf("%.15g %.15g %.15g %.15g\\n", f[0], f[1], f[2], f[3]);
  printf("%.15g %.15g %.15g %.15g\\n", k[0], k[5], k[4], k[2]);
  call(ISW_FORM_MASS); for (int i=0; i<4; i++) printf("%.15g %.15g %.15g %.15g\\n", k[i], k[i+4], k[i+8], k[i+12]);
  printf("%d\\n", touched(t.param, t.nParam));""")
   assert out[0] == [7, 1, 2]
   k, c, s = 200.0, 0.6, 0.8
   force = k*c*0.1
   assert out[1] == pytest.approx([-force*c, -force*s, force*c, force*s], rel=1e-13)
   assert out[2] == pytest.approx([k*c*c, k*s*s, k*c*s, -k*c*c], rel=1e-13)
   half = (rho or 0.0)*10.0*50.0/2
   assert out[3:7] == [pytest.approx([half if i == j else 0.0 for j in range(4)], rel=1e-13) for i in range(4)]
   assert out[-1] == [0]


# ------------------------------------------------------- in the program

LIBRARY = r"""
#include <windows.h>
#include <stdio.h>
#include <elementAPI.h>
// a bar between two nodes with one freedom; without mass it says nothing about it
extern "C" __declspec(dllexport) void ownBar(eleObj *t, modelState *s, double *k, double *f, int *isw, int *error) {
  *error = 0;
  if (*isw == ISW_INIT) {
    int d[3], n = 3; double v; OPS_GetIntInput(&n, d); n = 1; OPS_GetDoubleInput(&n, &v);
    t->tag = d[0]; t->nNode = 2; t->nDOF = 2; t->nParam = 1; t->nState = 0; t->nMat = 0;
    int none = 0; OPS_AllocateElement(t, &none, &none); t->node[0] = d[1]; t->node[1] = d[2]; t->param[0] = v;
  } else if (*isw == ISW_FORM_TANG_AND_RESID) {
    double a, b; int one = 1; OPS_GetNodeDisp(&t->node[0], &one, &a); OPS_GetNodeDisp(&t->node[1], &one, &b);
    double v = t->param[0]; k[0] = k[3] = v; k[1] = k[2] = -v; f[1] = v*(b - a); f[0] = -f[1];
    if (s->time > 0.) { printf("told %.12g\n", s->dt); fflush(stdout); } } }
"""

SCRIPT = """
model basic -ndm 1 -ndf 1
node 1 0; fix 1 1
set n 100
for {set i 2} {$i <= $n} {incr i} {node $i 0; mass $i 1.; element ownBar $i [expr $i-1] $i 50.}
timeSeries Constant 1; pattern Plain 1 1 {load 2 3.}
constraints Plain; numberer Plain; system BandGeneral; test NormDispIncr 1e-12 20; algorithm Newton -initial
integrator Newmark 0.5 0.25; analysis Transient
puts "result [analyze 3 0.01] [nodeDisp 2 1] [nodeDisp 5 1]"
"""


@needs_compiler
@pytest.mark.skipif(sys.platform != 'win32' or not TCL_EXE, reason='needs Windows and OPENSEES_TCL_EXE')
def test_an_element_in_the_program(core, tmp_path):
   """100 bars, solved with the initial stiffness, against the program's own springs."""
   (tmp_path/'ownBar.cpp').write_text(LIBRARY)
   made = _compile(tmp_path/'ownBar.cpp', core, str(core/'win32Functions.cpp'), '-D_cdecl=__cdecl',
                   '-D_declspec=__declspec', '-shared', '-static', '-o', str(tmp_path/'ownBar.dll'))
   assert made.returncode == 0, made.stderr[:1000]
   own = SCRIPT.replace('element ownBar $i [expr $i-1] $i 50.',
                        'uniaxialMaterial Elastic $i 50.; element zeroLength $i [expr $i-1] $i -mat $i -dir 1')
   results = []
   for name, script in (('dll', SCRIPT), ('own', own)):
      (tmp_path/(name + '.tcl')).write_text(script)
      run = subprocess.run([TCL_EXE, name + '.tcl'], cwd=tmp_path, capture_output=True, text=True, timeout=60)
      line = re.search(r'result\s+(\S+)\s+(\S+)\s+(\S+)', run.stdout + run.stderr)
      assert run.returncode == 0 and line, (run.returncode, (run.stdout + run.stderr)[-600:])
      results.append([float(w) for w in line.groups()])
      if name == 'dll':
         told = {float(w) for w in re.findall(r'told (\S+)', run.stdout)}
         assert told and all(math.isclose(dt, 0.01, rel_tol=1e-9) for dt in told), told
   assert results[0] == pytest.approx(results[1], rel=1e-10, abs=0.0) and results[1][2] > 0.0
