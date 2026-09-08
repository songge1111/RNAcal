# -*- mode: python ; coding: utf-8 -*-
import sys
import os

block_cipher = None

# 获取项目根目录
PROJ_PATH = os.path.dirname(os.path.abspath(SPEC))

# 定义数据文件
added_files = [
    ('configfiles/dna_residue.ini', 'configfiles'),
    ('configfiles/rna_residue.ini', 'configfiles'),
    ('configfiles/rna_modification.ini', 'configfiles'),
    ('configfiles/dna_modification.ini', 'configfiles'),
    ('configfiles/losstype_vcurrent.ini', 'configfiles'),
    ('configfiles/prime5_termini.ini', 'configfiles'),
    ('configfiles/prime3_termini.ini', 'configfiles'),
    ('configfiles/isotope_new.DAT', 'configfiles'),
    ('configfiles/aa.ini', 'configfiles'),
    ('configfiles/element.ini', 'configfiles'),

    ('configfiles/manual.md', 'configfiles'),

    ('icons/RNAcal.png', 'icons'),
    ('images', 'images'),
]

a = Analysis(
             ['main.py'],
             pathex=[PROJ_PATH, os.path.join(PROJ_PATH, 'scripts')],
             binaries=[],
             datas=added_files,
             hiddenimports=[],
             hookspath=[],
             hooksconfig={},
             runtime_hooks=[],
             excludes=[],
             win_no_prefer_redirects=False,
             win_private_assemblies=False,
             cipher=block_cipher,
             noarchive=False)

pyz = PYZ(a.pure, a.zipped_data,
             cipher=block_cipher)
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='RNAcalulator',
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
app = BUNDLE(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    name='RNAcal 1.2.10.app',
    icon='/Users/songge/RNA/RNAcalculator/icons/RNAcal.png',
    bundle_identifier=None,
    info_plist={
        'CFBundleName': 'RNAcalulator',
        'CFBundleDisplayName': 'RNAcal',
        'CFBundleGetInfoString': "Your App Description",
        'CFBundleIdentifier': "com.nibs.donglab.RNAcal",
        'CFBundleVersion': "1.2.10",
        'CFBundleShortVersionString': "1.2.10",
        'NSHumanReadableCopyright': u"Copyright © 2024, NIBS Meng-Qiu Dong Lab, All Rights Reserved",
        'NSHighResolutionCapable': 'True'
    },
)

# 设置 clean_build=True
clean_build = True