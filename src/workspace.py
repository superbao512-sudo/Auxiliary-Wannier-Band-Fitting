"""Workspace and template handling. No file creation at import time."""
from __future__ import annotations

import sys
from pathlib import Path
from .config import read_settings
from .default_inputs import DEFAULT_INPUTS_DAT

APP_ROOT = Path(sys.executable).resolve().parent if getattr(sys, "frozen", False) else Path(__file__).resolve().parents[1]
REFERENCE_INPUT_DAT = APP_ROOT / "input.dat"
BACKENDS = ("VASP", "QE", "EPW")
USER_WORK = APP_ROOT / "user_work"
INPUT_DAT = USER_WORK / "input.dat"
INPUTS_FILE = USER_WORK / "inputs-file"
OUTPUTS_FILE = USER_WORK / "outputs-file"


def resolve_root(value):
    path = Path(value).expanduser()
    return (path if path.is_absolute() else USER_WORK / path).resolve()


def configure(workdir=None, input_file=None):
    """-in alone anchors the workspace at the control file's parent."""
    global USER_WORK, INPUT_DAT, INPUTS_FILE, OUTPUTS_FILE
    work = Path(workdir).expanduser().resolve() if workdir else None
    if input_file:
        conf = Path(input_file).expanduser()
        if not conf.is_absolute() and work is not None:
            conf = work / conf
        conf = conf.resolve()
        work = work or conf.parent
    else:
        work = work or (APP_ROOT / "user_work")
        conf = work / "input.dat"
    USER_WORK, INPUT_DAT = work, conf
    INPUTS_FILE, OUTPUTS_FILE = work / "inputs-file", work / "outputs-file"
    if conf.is_file():
        cfg = read_settings(conf)
        INPUTS_FILE = resolve_root(cfg.get("input_root", "./inputs-file"))
        OUTPUTS_FILE = resolve_root(cfg.get("output_root", "./outputs-file"))
        if INPUTS_FILE == OUTPUTS_FILE or any(
                (INPUTS_FILE / b).resolve() == (OUTPUTS_FILE / b).resolve() for b in BACKENDS):
            raise ValueError("input_root 与 output_root 不能指向相同的数据目录")
        return cfg
    return {}


def backend_input_dir(backend):
    return INPUTS_FILE / backend.upper()


def backend_output_dir(backend):
    return OUTPUTS_FILE / backend.upper()


def expected_dirs():
    return [USER_WORK, INPUTS_FILE, OUTPUTS_FILE] + [
        root / b for b in BACKENDS for root in (INPUTS_FILE, OUTPUTS_FILE)]


def is_initialized():
    # A custom batch job may supply only its own backend and control file.
    return INPUT_DAT.is_file()


def init_workspace(overwrite_inputs=False):
    for path in expected_dirs():
        path.mkdir(parents=True, exist_ok=True)
    if INPUT_DAT.exists() and not overwrite_inputs:
        if not INPUT_DAT.is_file():
            raise ValueError(f"配置路径不是文件：{INPUT_DAT}")
        return False
    INPUT_DAT.parent.mkdir(parents=True, exist_ok=True)
    with INPUT_DAT.open("w" if overwrite_inputs else "x", encoding="utf-8", newline="\n") as stream:
        stream.write(DEFAULT_INPUTS_DAT)
    return True


def config_path():
    return INPUT_DAT


def require_workspace():
    if not is_initialized():
        raise FileNotFoundError(f"未初始化 user_work 或未找到 {INPUT_DAT}。请先执行 --task init。")
