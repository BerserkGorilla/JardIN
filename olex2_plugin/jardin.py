"""JardIN structure solution (direct methods, intrinsic phasing and charge
flipping, with the CFA or the AAR iteration).

JardIN is run like the other external solution programs: Olex2 copies
<name>.ins and <name>.hkl to the temp folder, JardIN solves there and writes
<name>_solved.res, which is copied to <name>.res for the usual pick-up
(RunPrg.doFileResInsMagic and reloadStructureAtreap).

The executable is found by find_jardin(): the user.solution.jardin_path
setting (the executable or its folder) first, then JardIN.exe / jardin on the
system PATH. The JardIN desktop build (JardIN.exe) runs its command line when
the first argument is --cli; a plain command-line build does not need it.
"""
import os
import re
import shlex
import subprocess

from Method import Method_solution
import phil_interface
from olexFunctions import OV
import olx

JARDIN_EXECS = ["JardIN.exe", "jardin.exe", "jardin"]

_cli_flag_cache = {}


def _is_pyinstaller_workcopy(exe):
  """True for the half-built executable PyInstaller leaves in build/<name>/:
  it has no _internal folder and cannot start (missing python DLL)."""
  d = os.path.dirname(os.path.abspath(exe))
  if os.path.isdir(os.path.join(d, '_internal')):
    return False
  try:
    names = os.listdir(d)
  except OSError:
    return False
  return any(n.startswith('PYZ-') and n.endswith('.toc') for n in names) or \
    any(n.endswith('.pkg') for n in names)


def _usable(exe):
  """`exe` itself, its dist/ counterpart if it is a PyInstaller work copy,
  or None."""
  if not exe or not os.path.isfile(exe):
    return None
  if not _is_pyinstaller_workcopy(exe):
    return exe
  d = os.path.dirname(os.path.abspath(exe))
  name = os.path.basename(d)
  project = os.path.dirname(os.path.dirname(d))  # .../<project>/build/<name>
  alt = os.path.join(project, 'dist', name, os.path.basename(exe))
  if os.path.isfile(alt) and not _is_pyinstaller_workcopy(alt):
    return alt
  return None


def _search_dir(d):
  """JardIN executable in folder `d`, or in the dist/JardIN folder of a
  JardIN project folder."""
  for sub in ('', os.path.join('dist', 'JardIN')):
    for name in JARDIN_EXECS:
      found = _usable(os.path.join(d, sub, name))
      if found:
        return found
  return None


def find_jardin():
  """Full path of the JardIN executable, or None."""
  setting = str(OV.GetParam('user.solution.jardin_path', '') or '').strip().strip('"')
  if setting:
    if os.path.isfile(setting):
      found = _usable(setting)
      if found:
        return found
      print("JardIN: %s is an unfinished PyInstaller build copy and no dist "
            "copy was found next to it." % setting)
    elif os.path.isdir(setting):
      found = _search_dir(setting)
      if found:
        return found
  for name in JARDIN_EXECS:
    try:
      a = olx.file.Which(name)
    except Exception:
      a = None
    found = _usable(a)
    if found:
      return found
  return None


def _needs_cli_flag(exe):
  """True when `exe` is the JardIN desktop build, which runs the solver's
  command line only after --cli. Checked once per executable."""
  if exe in _cli_flag_cache:
    return _cli_flag_cache[exe]
  needs = False
  try:
    flags = getattr(subprocess, 'CREATE_NO_WINDOW', 0)
    r = subprocess.run([exe, "--cli", "--help"], capture_output=True, text=True,
                       timeout=60, creationflags=flags)
    needs = r.returncode == 0 and "--method" in (r.stdout or "")
  except Exception:
    needs = False
  _cli_flag_cache[exe] = needs
  return needs


class Method_JardIN(Method_solution):

  def __init__(self, phil_object, jardin_method, extra_args=()):
    Method_solution.__init__(self, phil_object)
    self.jardin_method = jardin_method  # value of JardIN's --method
    self.extra_args = list(extra_args)  # e.g. --cf-algorithm aar

  def pre_solution(self, RunPrgObject):
    # Same reset as the SHELX programs: formula and space group of the model
    return Method_solution.pre_solution(self, RunPrgObject)

  def do_run(self, RunPrgObject):
    exe = _usable(str(RunPrgObject.shelx or '')) or find_jardin()
    if not exe:
      print("JardIN was not found. Put JardIN.exe on the PATH or set "
            "user.solution.jardin_path.")
      self.failure = True
      return
    self.failure = False
    temp = RunPrgObject.tempPath
    alias = RunPrgObject.shelx_alias
    olx.User("%s" % temp)

    ins = alias + ".ins"
    hkl = alias + ".hkl"
    if not os.path.exists(os.path.join(temp, ins)):
      olx.File(os.path.join(temp, ins))
    solved = os.path.join(temp, alias + "_solved.res")
    if os.path.exists(solved):
      os.remove(solved)

    user_args = []
    if self.command_line_options:
      try:
        user_args = shlex.split(self.command_line_options)
      except ValueError:
        user_args = self.command_line_options.split()

    args = []
    if _needs_cli_flag(exe):
      args.append("--cli")
    args += [ins, "--hkl", hkl, "--method", self.jardin_method,
             "--output", alias + "_jardin.cif"]
    # the method's own options, unless the command line sets them
    i = 0
    while i < len(self.extra_args):
      flag = self.extra_args[i]
      value = self.extra_args[i + 1:i + 2]         if i + 1 < len(self.extra_args) and         not self.extra_args[i + 1].startswith("--") else []
      if not any(a == flag or a.startswith(flag + "=") for a in user_args):
        args += [flag] + value
      i += 1 + len(value)
    if not any(a.startswith("--threads") for a in user_args):
      try:
        args += ["--threads", str(int(OV.GetThreadN()))]
      except Exception:
        pass
    args += user_args

    print("STARTING JardIN (%s): %s %s" % (self.name, os.path.basename(exe), " ".join(args)))
    exe_arg = '"%s"' % exe if ' ' in exe else exe
    if olx.Exec(exe_arg, *args, q=(not RunPrgObject.params.snum.shelx_output)):
      olx.WaitFor("process")

    if not os.path.exists(solved):
      print("JardIN did not write a solution (%s)." % os.path.basename(solved))
      self.failure = True
      return
    self._write_res(solved, os.path.join(temp, alias + ".res"))

  @staticmethod
  def _write_res(solved, res):
    """Copy JardIN's solution to <alias>.res, giving the ZERR line the cell
    e.s.d.s of the input (JardIN writes them as zeros)."""
    try:
      esds = olx.xf.au.GetCell('esd').replace(',', ' ')
    except Exception:
      esds = None
    with open(solved, 'r') as f:
      lines = f.readlines()
    out = []
    for line in lines:
      if esds and line.upper().startswith('ZERR'):
        toks = line.split()
        z = toks[1] if len(toks) > 1 else str(olx.xf.au.GetZ())
        line = "ZERR %s %s\n" % (z, esds)
      out.append(line)
    with open(res, 'w') as f:
      f.writelines(out)

  def post_solution(self, RunPrgObject):
    Method_solution.post_solution(self, RunPrgObject)


_jardin_phil_template = """
name = '%(name)s'
  .type=str
display = '%(name)s'
  .type=str
atom_sites_solution=%(sites)s
  .type=str
instructions {
  command_line
    .optional=False
    .caption='Command line'
  {
    values {
      Options=''
        .type=str
    }
    default=True
      .type=bool
  }
}
"""

jardin_intrinsic_phil = phil_interface.parse(
  _jardin_phil_template % {'name': 'Intrinsic Phasing', 'sites': 'dual'},
  process_includes=True)

jardin_direct_phil = phil_interface.parse(
  _jardin_phil_template % {'name': 'Direct Methods', 'sites': 'direct'},
  process_includes=True)

jardin_cf_phil = phil_interface.parse(
  _jardin_phil_template % {'name': 'Charge Flipping', 'sites': 'iterative'},
  process_includes=True)

jardin_aar_phil = phil_interface.parse(
  _jardin_phil_template % {'name': 'Charge Flipping (AAR)',
                           'sites': 'iterative'},
  process_includes=True)
