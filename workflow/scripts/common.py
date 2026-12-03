"""Small I/O helpers shared by the workflow stages."""

import hashlib
import json
import os
import shlex
import subprocess
import tempfile
from pathlib import Path


def read_json(path):
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False
    ) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(data, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
            handle.flush()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def sha256(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def record(stage, status, reason, log_path, *, error_detail="", **extra):
    return dict(
        stage=stage,
        status=status,
        reason=reason,
        error_detail=error_detail,
        log_path=str(log_path) if log_path else "",
        **extra,
    )


def command(args, log_path, *, cwd=None, env=None, capture=False):
    args = list(map(str, args))
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("ab", buffering=0) as handle:
        handle.write(f"\n$ {shlex.join(args)}\n".encode())
        try:
            result = subprocess.run(
                args,
                cwd=cwd,
                env=env,
                stdout=subprocess.PIPE if capture else handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
        except OSError as exc:
            handle.write(f"Launch error: {exc}\n".encode())
            raise
        if capture:
            handle.write(result.stdout)
            result.stdout = result.stdout.decode(errors="replace")
        handle.write(f"\nExit status: {result.returncode}\n".encode())
        result.check_returncode()
        return result
