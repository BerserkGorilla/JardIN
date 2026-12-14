# -*- mode: python ; coding: utf-8 -*-
from PyInstaller.utils.hooks import collect_all

datas = [('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/backends/direct_methods.dll', 'backends'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/index.html', 'gui'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/app.js', 'gui'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/jardin-data.js', 'gui'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/jardin-views.js', 'gui'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/style.css', 'gui'), ('C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/gui/README.md', 'gui')]
binaries = []
hiddenimports = ['main']
tmp_ret = collect_all('gemmi')
datas += tmp_ret[0]; binaries += tmp_ret[1]; hiddenimports += tmp_ret[2]


a = Analysis(
    ['C:/Users/LocalAdmin/Documents/PhD/Crystallographic_Things/Structure_solution/JardIN/jardin_gui.py'],
    pathex=[],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='JardIN',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)
coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='JardIN',
)
