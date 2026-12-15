"""Locate or compile the htslib-based DEL scanner."""
from __future__ import annotations

import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile


PACKAGE_DIR = Path(__file__).resolve().parent
SOURCE = PACKAGE_DIR / "scanner.cpp"
BINARY = PACKAGE_DIR / "_bin" / "scan_del"


def _candidate_htslib_prefixes():
    for env_name in ("HTSLIB_DIR", "HTSLIB_PREFIX"):
        value = os.environ.get(env_name)
        if value:
            yield Path(value)
    yield Path("/home/lgb/biosoft/htslib-1.15.1")
    yield Path("/usr/local")
    yield Path("/usr")


def _pkg_config_env(prefix: Path) -> dict:
    env = os.environ.copy()
    pc = prefix / "lib" / "pkgconfig"
    if pc.is_dir():
        current = env.get("PKG_CONFIG_PATH", "")
        env["PKG_CONFIG_PATH"] = str(pc) + (os.pathsep + current if current else "")
    lib = prefix / "lib"
    if lib.is_dir():
        current = env.get("LD_LIBRARY_PATH", "")
        env["LD_LIBRARY_PATH"] = str(lib) + (os.pathsep + current if current else "")
    return env


def compile_scanner(destination: Path | None = None, jobs: int = 1) -> Path:
    """Compile ``scanner.cpp`` and return the executable path."""
    destination = destination or BINARY
    destination.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    prefixes = list(_candidate_htslib_prefixes())
    errors = []
    for prefix in prefixes:
        if not (prefix / "include" / "htslib" / "sam.h").is_file():
            continue
        env = _pkg_config_env(prefix)
        include = shlex.quote(str(prefix / "include"))
        library = shlex.quote(str(prefix / "lib"))
        command = [
            "g++", "-O3", "-std=c++17", f"-I{prefix / 'include'}",
            str(SOURCE), "-o", str(destination), f"-L{prefix / 'lib'}",
            "-lhts", "-lz", "-lpthread",
        ]
        try:
            subprocess.run(command, check=True, env=env, capture_output=True, text=True)
            destination.chmod(0o755)
            return destination
        except (OSError, subprocess.CalledProcessError) as exc:
            detail = getattr(exc, "stderr", "") or str(exc)
            errors.append(f"{prefix}: {detail}")
    raise RuntimeError("Unable to compile DEL scanner; install htslib development files.\n"
                       + "\n".join(errors))


def ensure_scanner() -> Path:
    """Return a usable scanner, compiling it on first use when necessary."""
    override = os.environ.get("DELSIGNAL_SCANNER")
    if override:
        path = Path(override).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"DELSIGNAL_SCANNER does not exist: {path}")
        return path
    if BINARY.is_file() and os.access(BINARY, os.X_OK):
        return BINARY
    # A source checkout may already have the standalone binary beside it.
    sibling = PACKAGE_DIR.parent / "scan_del"
    if sibling.is_file() and os.access(sibling, os.X_OK) and sibling.stat().st_mtime >= SOURCE.stat().st_mtime:
        return sibling
    return compile_scanner()
