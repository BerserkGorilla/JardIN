"""Build the JardIN desktop program (jardin_gui.py) as a standalone folder:

    make                      (the solver library first)
    python build_exe.py       (needs: pip install pyinstaller)

Result: dist/JardIN/JardIN.exe (Windows; dist/JardIN/JardIN elsewhere) with
the solver library, the educational viewer and Python inside - copy the
whole dist/JardIN folder; nothing else needs to be installed.

The folder also gets the Olex2 integration: olex2/jardin.py (the Olex2
module) and JardIN_Olex2_Setup.exe, which adds JardIN to an Olex2
installation (olex2_plugin/install_olex2.py).
"""
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import main  # noqa: E402

VIEWER_FILES = ["index.html", "app.js", "jardin-data.js", "jardin-views.js",
                "style.css", "README.md"]


def build() -> int:
    try:
        import PyInstaller.__main__
    except ImportError:
        print("PyInstaller is missing: pip install pyinstaller")
        return 1
    library = ROOT / "backends" / main.SOLVER_LIBRARY_NAME
    if not library.is_file():
        print(f"{library} is missing: run make first")
        return 1
    data = [f"{library}:backends"]
    data += [f"{ROOT / 'gui' / name}:gui" for name in VIEWER_FILES
             if (ROOT / "gui" / name).is_file()]
    arguments = [
        str(ROOT / "jardin_gui.py"),
        "--name", "JardIN",
        "--windowed",            # no console window
        "--noconfirm",
        "--clean",
        "--distpath", str(ROOT / "dist"),
        "--workpath", str(ROOT / "build"),
        "--specpath", str(ROOT / "build"),
        "--hidden-import", "main",
        "--collect-all", "gemmi",
    ]
    for item in data:
        arguments += ["--add-data", item]
    PyInstaller.__main__.run(arguments)
    folder = ROOT / "dist" / "JardIN"
    exe = folder / ("JardIN.exe" if sys.platform == "win32" else "JardIN")
    print(f"\nBuilt: {exe}")
    return build_olex2_setup(folder)


def build_olex2_setup(folder: Path) -> int:
    """olex2/jardin.py and the one-file JardIN_Olex2_Setup executable in
    the program folder."""
    plugin = ROOT / "olex2_plugin"
    (folder / "olex2").mkdir(exist_ok=True)
    shutil.copyfile(plugin / "jardin.py", folder / "olex2" / "jardin.py")
    shutil.copyfile(plugin / "README_Olex2.txt", folder / "README_Olex2.txt")
    work = ROOT / "build" / "olex2_setup"
    result = subprocess.run([
        sys.executable, "-m", "PyInstaller",
        str(plugin / "install_olex2.py"),
        "--name", "JardIN_Olex2_Setup",
        "--onefile", "--console", "--noconfirm", "--clean",
        "--distpath", str(work / "dist"),
        "--workpath", str(work / "build"),
        "--specpath", str(work),
        # standard library only: keep it small
        "--exclude-module", "tkinter", "--exclude-module", "gemmi",
        "--exclude-module", "numpy", "--exclude-module", "main",
    ])
    if result.returncode != 0:
        print("Building JardIN_Olex2_Setup failed")
        return 1
    name = "JardIN_Olex2_Setup" + (".exe" if sys.platform == "win32" else "")
    shutil.copyfile(work / "dist" / name, folder / name)
    print(f"Built: {folder / name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(build())
