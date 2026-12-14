"""Add JardIN to Olex2 as a structure-solution program (or remove it).

Built by build_exe.py as dist/JardIN/JardIN_Olex2_Setup.exe, next to
JardIN.exe and olex2/jardin.py.  Run it (double-click) and restart Olex2:
JardIN then appears among the solution programs with the methods Direct
Methods, Intrinsic Phasing, Charge Flipping and Charge Flipping (AAR).

What it changes in the Olex2 folder:
  util/pyUtil/PyToolLib/method_imp/jardin.py   copied (the JardIN module)
  util/pyUtil/PyToolLib/ExternalPrgParameters.py
      the JardIN program and its methods, added to the solution programs
  params.phil
      JardIN in the solution-program choice, 'Charge Flipping (AAR)' in the
      solution-method choice, JardIN's command-line setting and
      user.solution.jardin_path (set to this JardIN folder)
and, per user, in %APPDATA%/Olex2Data/<id>/.options of that installation:
      the JardIN folder added to Olex2's program search path (path=...),
      so that Olex2 lists JardIN among the available programs

Every edit is checked before anything is written: if a file does not look
as expected nothing is changed.  Each file is backed up once as
<file>.before-jardin.  Running it again is harmless (it updates jardin.py
and the JardIN path).  Added blocks are marked so --uninstall removes them.

    JardIN_Olex2_Setup.exe [--olex2-dir DIR] [--jardin-dir DIR]
                           [--uninstall] [--yes]
"""
import argparse
import ctypes
import glob
import os
import re
import shutil
import subprocess
import sys

TAG = "JardIN (added by JardIN_Olex2_Setup; remove with --uninstall)"
BEGIN = ">>> " + TAG
END = "<<< JardIN"
AAR = "'Charge Flipping (AAR)'"
BACKUP_SUFFIX = ".before-jardin"

EPP = os.path.join("util", "pyUtil", "PyToolLib", "ExternalPrgParameters.py")
METHOD_DIR = os.path.join("util", "pyUtil", "PyToolLib", "method_imp")
PARAMS = "params.phil"

PROGRAM_BLOCK = [
    "from method_imp.jardin import (Method_JardIN, JARDIN_EXECS, find_jardin,",
    "  jardin_intrinsic_phil, jardin_direct_phil, jardin_cf_phil,",
    "  jardin_aar_phil)",
    "JardIN = Program(",
    "  name='JardIN',",
    "  program_type='solution',",
    "  author=\"F. Jardim\",",
    "  reference=\"Jardim, F. JardIN: structure solution by direct methods, "
    "intrinsic phasing and charge flipping (unpublished).\",",
    "  brief_reference=\"Jardim, unpublished\",",
    "  execs=JARDIN_EXECS,",
    "  phil_entry_name=\"JardIN\")",
    "# Olex2 builds whose which_program supports it find JardIN this way too",
    "JardIN.locate = find_jardin",
    "JardIN.addMethod(Method_JardIN(jardin_intrinsic_phil, 'intrinsic-phasing'))",
    "JardIN.addMethod(Method_JardIN(jardin_direct_phil, 'direct'))",
    "JardIN.addMethod(Method_JardIN(jardin_cf_phil, 'charge-flipping',",
    "                               [\"--cf-algorithm\", \"cfa\"]))",
    "JardIN.addMethod(Method_JardIN(jardin_aar_phil, 'charge-flipping',",
    "                               [\"--cf-algorithm\", \"aar\"]))",
]

COMMAND_LINE_BLOCK = [
    "JardIN",
    ".short_caption = 'Program specific command line'",
    "{",
    "  command_line = ''",
    "  .type = str",
    "}",
]

JARDIN_EXECS = ("JardIN.exe", "jardin.exe", "jardin")


class SetupError(Exception):
    pass


# ---------------------------------------------------------------------------
# text files: lines without line ends, written back with the same ending
# ---------------------------------------------------------------------------

class TextFile:
    def __init__(self, path):
        self.path = path
        with open(path, "rb") as f:
            raw = f.read()
        try:
            self.encoding = "utf-8"
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            self.encoding = "latin-1"
            text = raw.decode("latin-1")
        self.eol = "\r\n" if "\r\n" in text else "\n"
        self.final_eol = text.endswith(("\n", "\r"))
        self.lines = text.splitlines()
        self.original = list(self.lines)

    def changed(self):
        return self.lines != self.original

    def text(self):
        out = self.eol.join(self.lines)
        return out + self.eol if self.final_eol else out

    def write(self):
        backup = self.path + BACKUP_SUFFIX
        if not os.path.exists(backup):
            shutil.copy2(self.path, backup)
        temp = self.path + ".jardin-tmp"
        with open(temp, "w", encoding=self.encoding, newline="") as f:
            f.write(self.text())
        os.replace(temp, self.path)


def indent_of(line):
    return line[:len(line) - len(line.lstrip())]


def find_marked(lines, comment):
    """(begin, end) indices of the marked block, or None."""
    begin = end = None
    for i, line in enumerate(lines):
        s = line.strip()
        if s == comment + " " + BEGIN:
            begin = i
        elif s == comment + " " + END and begin is not None:
            end = i
            break
    return (begin, end) if begin is not None and end is not None else None


def marked(block, indent, comment):
    return ([indent + comment + " " + BEGIN] + [indent + b for b in block] +
            [indent + comment + " " + END])


# ---------------------------------------------------------------------------
# ExternalPrgParameters.py
# ---------------------------------------------------------------------------

def epp_install(f, notes):
    lines = f.lines
    spd = next((i for i, l in enumerate(lines)
                if re.match(r"\s*SPD\s*=\s*ExternalProgramDictionary\(\)", l)),
               None)
    if spd is None:
        raise SetupError("ExternalPrgParameters.py: the line "
                         "'SPD = ExternalProgramDictionary()' was not found.")
    # the loop that registers the solution programs
    loop = next((i for i in range(spd + 1, min(spd + 10, len(lines)))
                 if re.match(r"\s*for\s+prg\s+in\s*\(", lines[i])), None)
    if loop is None:
        raise SetupError("ExternalPrgParameters.py: the loop "
                         "'for prg in (...)' after SPD was not found.")
    close = next((i for i in range(loop, min(loop + 10, len(lines)))
                  if re.search(r"\)\s*:\s*$", lines[i])), None)
    if close is None:
        raise SetupError("ExternalPrgParameters.py: the end of the "
                         "'for prg in (...):' loop was not found.")
    has_block = find_marked(lines, "#") is not None
    has_manual = not has_block and any(
        re.match(r"\s*JardIN\s*=\s*Program\(", l) for l in lines)
    in_loop = any(re.search(r"\bJardIN\b", lines[i])
                  for i in range(loop, close + 1))
    if has_manual:
        notes.append("ExternalPrgParameters.py: JardIN is already defined "
                     "(added by hand); left as it is.")
    elif not has_block:
        block = marked(PROGRAM_BLOCK, indent_of(lines[spd]), "#")
        lines[spd:spd] = block + [""]
        shift = len(block) + 1
        loop += shift
        close += shift
    if not in_loop:
        lines[close] = re.sub(r"\)\s*:\s*$", ", JardIN):", lines[close])


def epp_uninstall(f, notes):
    lines = f.lines
    span = find_marked(lines, "#")
    if span:
        begin, end = span
        stop = end + 1
        if stop < len(lines) and lines[stop].strip() == "":
            stop += 1
        del lines[begin:stop]
    elif any(re.match(r"\s*JardIN\s*=\s*Program\(", l) for l in lines):
        notes.append("ExternalPrgParameters.py: JardIN was added by hand, "
                     "not by this program; left as it is.")
        return
    for i, l in enumerate(lines):
        if re.match(r"\s*for\s+prg\s+in\s*\(", l) or ", JardIN)" in l:
            lines[i] = re.sub(r",\s*JardIN(?=\s*\))", "", l)


# ---------------------------------------------------------------------------
# params.phil
# ---------------------------------------------------------------------------

def scope_line(lines, name, start=0, stop=None, depth_indent=None):
    """Index of a line opening the scope `name` (`name` or `name{`)."""
    stop = len(lines) if stop is None else stop
    for i in range(start, stop):
        s = lines[i].strip()
        if re.fullmatch(re.escape(name) + r"\s*\{?", s):
            if depth_indent is None or indent_of(lines[i]) == depth_indent:
                return i
    return None


def scope_end(lines, i):
    """Index of the '}' closing the scope opened at or after line i."""
    depth = 0
    opened = False
    for j in range(i, len(lines)):
        code = lines[j].split("#", 1)[0]
        for ch in code:
            if ch == "{":
                depth += 1
                opened = True
            elif ch == "}":
                depth -= 1
                if opened and depth == 0:
                    return j
    return None


def snum_solution(lines):
    snum = scope_line(lines, "snum", depth_indent="")
    if snum is None:
        raise SetupError("params.phil: the snum scope was not found.")
    snum_end = scope_end(lines, snum)
    sol = scope_line(lines, "solution", snum, snum_end)
    if sol is None:
        raise SetupError("params.phil: snum.solution was not found.")
    return sol, scope_end(lines, sol)


def choice_line(lines, start, stop, name):
    for i in range(start, stop):
        if re.match(r"\s*" + name + r"\s*=", lines[i]):
            return i
    raise SetupError("params.phil: snum.solution.%s was not found." % name)


def phil_string(path):
    return '"%s"' % path.replace("\\", "/").replace('"', "")


def params_install(f, jardin_dir, notes):
    lines = f.lines
    sol, sol_end = snum_solution(lines)
    # 1. JardIN among the solution programs
    p = choice_line(lines, sol, sol_end, "program")
    if not re.search(r"(?<![\w'])\*?JardIN\b", lines[p]):
        if re.search(r"\bSuperflip\b", lines[p]):
            lines[p] = re.sub(r"\bSuperflip\b", "Superflip JardIN", lines[p],
                              count=1)
        else:
            lines[p] = re.sub(r"(program\s*=\s*)", r"\1JardIN ", lines[p],
                              count=1)
    # 2. the AAR method among the solution methods
    m = choice_line(lines, sol, sol_end, "method")
    if AAR not in lines[m]:
        cf = re.search(r"'\*?Charge Flipping'", lines[m])
        if cf:
            lines[m] = lines[m][:cf.end()] + " " + AAR + lines[m][cf.end():]
        else:
            lines[m] = re.sub(r"(method\s*=\s*)",
                              r"\1'Charge Flipping' " + AAR + " ",
                              lines[m], count=1)
    for name in ("'Direct Methods'", "'Intrinsic Phasing'"):
        if name not in lines[m]:
            lines[m] = re.sub(r"(method\s*=\s*)", r"\1" + name + " ",
                              lines[m], count=1)
    # 3. JardIN's command line (next to the other programs' ones)
    has_cl = any(lines[i].strip() == "JardIN" and i + 1 < len(lines) and
                 "Program specific command line" in lines[i + 1]
                 for i in range(sol, sol_end))
    if not has_cl:
        anchor = next((i for i in range(sol, sol_end - 1)
                       if re.fullmatch(r"[A-Za-z][\w.-]*", lines[i].strip())
                       and "Program specific command line" in lines[i + 1]),
                      None)
        if anchor is None:
            raise SetupError("params.phil: no 'Program specific command "
                             "line' setting was found in snum.solution.")
        lines[anchor:anchor] = marked(COMMAND_LINE_BLOCK,
                                      indent_of(lines[anchor]), "#")
    # 4. user.solution.jardin_path = this JardIN folder
    user = scope_line(lines, "user", depth_indent="")
    if user is None:
        raise SetupError("params.phil: the user scope was not found.")
    user_end = scope_end(lines, user)
    usol = scope_line(lines, "solution", user, user_end)
    if usol is None:
        raise SetupError("params.phil: user.solution was not found.")
    usol_end = scope_end(lines, usol)
    path_line = next((i for i in range(usol, usol_end)
                      if re.match(r"\s*jardin_path\s*=", lines[i])), None)
    value = phil_string(jardin_dir)
    if path_line is None:
        opener = usol if "{" in lines[usol] else usol + 1
        indent = indent_of(lines[usol]) + "  "
        lines[opener + 1:opener + 1] = marked(
            ["jardin_path = %s" % value,
             "  .type = str",
             "  .help = \"Full path of the JardIN executable or its folder. "
             "Leave empty to look for JardIN.exe or jardin on the system "
             "PATH.\""], indent, "#")
    else:
        old = lines[path_line]
        lines[path_line] = re.sub(r"(jardin_path\s*=\s*).*$",
                                  lambda mo: mo.group(1) + value, old)
        if old != lines[path_line]:
            notes.append("params.phil: jardin_path set to %s" % value)


def params_uninstall(f, notes):
    lines = f.lines
    while True:
        span = find_marked(lines, "#")
        if not span:
            break
        del lines[span[0]:span[1] + 1]
    try:
        sol, sol_end = snum_solution(lines)
    except SetupError:
        return
    for i in range(sol, sol_end):
        if re.match(r"\s*program\s*=", lines[i]):
            lines[i] = re.sub(r"\s+\*?JardIN\b", "", lines[i])
        elif re.match(r"\s*method\s*=", lines[i]):
            lines[i] = lines[i].replace(" " + AAR, "").replace(AAR + " ", "")
    if any(lines[i].strip() == "JardIN" for i in range(len(lines))) or \
            any(re.match(r"\s*jardin_path\s*=", l) for l in lines):
        notes.append("params.phil: JardIN settings added by hand were "
                     "left as they are.")


# ---------------------------------------------------------------------------
# finding things
# ---------------------------------------------------------------------------

def here():
    """The folder of this program (the JardIN folder when shipped)."""
    if getattr(sys, "frozen", False):
        return os.path.dirname(os.path.abspath(sys.executable))
    return os.path.dirname(os.path.abspath(__file__))


def find_module(base):
    for p in (os.path.join(base, "olex2", "jardin.py"),
              os.path.join(base, "jardin.py")):
        if os.path.isfile(p):
            return p
    return None


def find_jardin_dir(base):
    for d in (base, os.path.dirname(base),
              os.path.join(os.path.dirname(base), "dist", "JardIN")):
        if any(os.path.isfile(os.path.join(d, n)) for n in JARDIN_EXECS):
            return d
    return None


def is_olex2(d):
    return (os.path.isfile(os.path.join(d, EPP)) and
            os.path.isfile(os.path.join(d, PARAMS)) and
            os.path.isdir(os.path.join(d, METHOD_DIR)))


def olex2_candidates():
    roots = [os.environ.get(v) for v in
             ("ProgramFiles", "ProgramFiles(x86)", "ProgramW6432",
              "LOCALAPPDATA", "APPDATA", "USERPROFILE")]
    home = os.path.expanduser("~")
    roots += [os.path.join(home, "Documents"),
              os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs"),
              "C:\\"]
    found = []
    for r in roots:
        if not r or not os.path.isdir(r):
            continue
        for pattern in ("Olex2*", "olex2*", os.path.join("*", "Olex2*")):
            for d in glob.glob(os.path.join(r, pattern)):
                d = os.path.normpath(d)
                if os.path.isdir(d) and is_olex2(d) and d not in found:
                    found.append(d)
    return found


def olex2_running():
    if os.name != "nt":
        return False
    try:
        out = subprocess.run(["tasklist", "/FI", "IMAGENAME eq olex2.exe"],
                             capture_output=True, text=True,
                             creationflags=getattr(subprocess,
                                                   "CREATE_NO_WINDOW", 0))
        return "olex2.exe" in out.stdout.lower()
    except Exception:
        return False


def ask(prompt, interactive):
    if not interactive:
        return ""
    try:
        return input(prompt).strip()
    except EOFError:
        return ""


def choose_olex2(args, interactive):
    if args.olex2_dir:
        d = os.path.abspath(args.olex2_dir.strip('"'))
        if not is_olex2(d):
            raise SetupError("%s is not an Olex2 folder (it needs %s, %s and "
                             "%s)." % (d, PARAMS, EPP, METHOD_DIR))
        return d
    found = olex2_candidates()
    if len(found) == 1:
        print("Olex2 found: %s" % found[0])
        return found[0]
    if found:
        print("Olex2 installations found:")
        for i, d in enumerate(found, 1):
            print("  %d. %s" % (i, d))
        answer = ask("Which one (number, or a folder path)? ", interactive)
        if answer.isdigit() and 1 <= int(answer) <= len(found):
            return found[int(answer) - 1]
        if not answer:
            raise SetupError("No Olex2 folder chosen (use --olex2-dir).")
    else:
        print("No Olex2 installation was found in the usual places.")
        answer = ask("Olex2 folder (the one with olex2.exe): ", interactive)
        if not answer:
            raise SetupError("No Olex2 folder given (use --olex2-dir).")
    d = os.path.abspath(answer.strip('"'))
    if not is_olex2(d):
        raise SetupError("%s is not an Olex2 folder." % d)
    return d


# ---------------------------------------------------------------------------
# administrator rights (Olex2 in Program Files)
# ---------------------------------------------------------------------------

def writable(paths):
    for p in paths:
        try:
            if os.path.isdir(p):
                test = os.path.join(p, ".jardin-write-test")
                with open(test, "w"):
                    pass
                os.remove(test)
            else:
                with open(p, "r+b"):
                    pass
        except PermissionError:
            return False
        except OSError:
            continue
    return True


def is_admin():
    try:
        return bool(ctypes.windll.shell32.IsUserAnAdmin())
    except Exception:
        return False


def relaunch_as_admin(extra):
    args = sys.argv[1:] + extra
    if getattr(sys, "frozen", False):
        exe, params = sys.executable, subprocess.list2cmdline(args)
    else:
        exe = sys.executable
        params = subprocess.list2cmdline([os.path.abspath(__file__)] + args)
    rc = ctypes.windll.shell32.ShellExecuteW(None, "runas", exe, params,
                                             None, 1)
    return rc > 32


# ---------------------------------------------------------------------------

def run(args, interactive):
    base = here()
    olex2 = choose_olex2(args, interactive)
    epp_path = os.path.join(olex2, EPP)
    params_path = os.path.join(olex2, PARAMS)
    module_target = os.path.join(olex2, METHOD_DIR, "jardin.py")
    targets = [epp_path, params_path, os.path.join(olex2, METHOD_DIR)]

    if not writable(targets):
        if os.name == "nt" and not is_admin():
            print("Olex2's folder needs administrator rights; asking for "
                  "them...")
            if relaunch_as_admin(["--olex2-dir", olex2, "--yes"]):
                print("The setup continues in the new window.")
                return 0
        raise SetupError("Cannot write to %s. Run this program as "
                         "administrator." % olex2)

    notes = []
    epp = TextFile(epp_path)
    params = TextFile(params_path)
    if args.uninstall:
        epp_uninstall(epp, notes)
        params_uninstall(params, notes)
    else:
        module = find_module(base)
        if module is None:
            raise SetupError("olex2/jardin.py was not found next to this "
                             "program; keep the JardIN folder complete.")
        jardin_dir = args.jardin_dir or find_jardin_dir(base)
        if not jardin_dir:
            raise SetupError("JardIN.exe was not found next to this program "
                             "(use --jardin-dir).")
        jardin_dir = os.path.abspath(jardin_dir)
        epp_install(epp, notes)
        params_install(params, jardin_dir, notes)

    data_dirs = olex2_data_dirs(olex2)
    path_dir = (os.path.abspath(args.jardin_dir) if args.jardin_dir
                else find_jardin_dir(base)) if args.uninstall else jardin_dir

    # everything checked: now write
    action = "Removing JardIN from" if args.uninstall else "Adding JardIN to"
    print("%s %s" % (action, olex2))
    if olex2_running():
        print("Olex2 is running. Close it first: Olex2 rewrites its settings "
              "when it closes.")
        if interactive and not args.yes:
            ask("Press Enter when Olex2 is closed... ", interactive)
    if not args.yes and interactive:
        if ask("Continue? [Y/n] ", interactive).lower() in ("n", "no"):
            print("Nothing changed.")
            return 1
    for f in (epp, params):
        if f.changed():
            f.write()
            print("  updated %s (backup: %s)" % (
                os.path.relpath(f.path, olex2),
                os.path.basename(f.path) + BACKUP_SUFFIX))
        else:
            print("  %s: nothing to change" % os.path.relpath(f.path, olex2))
    if args.uninstall:
        if os.path.isfile(module_target):
            os.remove(module_target)
            print("  removed %s" % os.path.relpath(module_target, olex2))
    else:
        shutil.copyfile(module, module_target)
        print("  copied jardin.py to %s" % os.path.relpath(module_target,
                                                            olex2))
        print("  JardIN folder: %s" % jardin_dir)
    if path_dir:
        for d in data_dirs:
            try:
                if options_path_edit(d, path_dir, args.uninstall):
                    print("  %s the Olex2 program search path (%s)" % (
                        "removed the JardIN folder from" if args.uninstall
                        else "added the JardIN folder to",
                        os.path.join(d, ".options")))
            except OSError as e:
                notes.append("could not update %s: %s" % (
                    os.path.join(d, ".options"), e))
    if not data_dirs and not args.uninstall:
        notes.append("this Olex2 has not been started yet on this account, "
                     "so its program search path could not be set: start "
                     "Olex2 once, close it, and run this setup again (or "
                     "add %s to the system PATH)." % jardin_dir)
    for n in notes:
        print("  note: " + n)
    if olex2_running():
        print("Olex2 is running: restart it to see the change.")
    elif not args.uninstall:
        print("Start Olex2: JardIN is among the structure-solution programs.")
    return 0


# ---------------------------------------------------------------------------
# Olex2's program search path: %APPDATA%/Olex2Data/<id>/.options, path=...
# (<id>/app.md5 names the installation on its first line: ...\olex2.dll)
# ---------------------------------------------------------------------------

def same_dir(a, b):
    return (os.path.normcase(os.path.normpath(a)) ==
            os.path.normcase(os.path.normpath(b)))


def olex2_data_dirs(olex2):
    root = os.path.join(os.environ.get("APPDATA", ""), "Olex2Data")
    found = []
    for md5 in glob.glob(os.path.join(root, "*", "app.md5")):
        try:
            with open(md5, "r", encoding="utf-8", errors="replace") as f:
                first = f.readline().strip()
        except OSError:
            continue
        if first and same_dir(os.path.dirname(first), olex2):
            found.append(os.path.dirname(md5))
    return found


def options_path_edit(data_dir, jardin_dir, remove):
    """Add (or remove) jardin_dir in path= of data_dir/.options; returns
    True when the file changed."""
    options = os.path.join(data_dir, ".options")
    if os.path.isfile(options):
        f = TextFile(options)
    else:
        if remove:
            return False
        f = TextFile.__new__(TextFile)
        f.path, f.encoding, f.final_eol = options, "utf-8", True
        f.eol = "\r\n"
        f.lines, f.original = [], []
    i = next((k for k, l in enumerate(f.lines)
              if l.split("=", 1)[0].strip().lower() == "path"), None)
    entries = [] if i is None else f.lines[i].split("=", 1)[1].split(";")
    kept = [e for e in entries if e.strip() and
            not same_dir(e.strip(), jardin_dir)]
    if not remove:
        kept.append(jardin_dir)
    if [e for e in entries if e.strip()] == kept:
        return False
    line = "path=" + ";".join(kept)
    if i is None:
        f.lines.append(line)
    elif kept:
        f.lines[i] = line
    else:
        del f.lines[i]
    if not os.path.isfile(options):
        with open(options, "w", encoding="utf-8", newline="") as out:
            out.write(f.text())
    else:
        f.write()
    return True


def main():
    parser = argparse.ArgumentParser(
        description="Add JardIN to Olex2 as a structure-solution program.")
    parser.add_argument("--olex2-dir", help="the Olex2 folder (default: "
                        "found automatically)")
    parser.add_argument("--jardin-dir", help="the folder of JardIN.exe "
                        "(default: the folder of this program)")
    parser.add_argument("--uninstall", action="store_true",
                        help="remove JardIN from Olex2")
    parser.add_argument("--yes", action="store_true",
                        help="do not ask for confirmation")
    args = parser.parse_args()
    interactive = sys.stdin is not None and sys.stdin.isatty()
    double_clicked = getattr(sys, "frozen", False) and len(sys.argv) == 1
    try:
        code = run(args, interactive)
    except SetupError as e:
        print("Error: %s" % e)
        print("Nothing was changed.")
        code = 1
    except Exception as e:  # unexpected: show it, do not lose the window
        print("Unexpected error: %r" % e)
        code = 2
    if (double_clicked or "--yes" in sys.argv) and interactive:
        ask("\nPress Enter to close.", interactive)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
