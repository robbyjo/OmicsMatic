# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the host configuration shared by the original nf-core 1.2.1 scientific workflows."""
import os
from pathlib import Path


def prepare_userspace(home: Path, cpus: int, memory_bytes: int):
    """Bind the installed runner; the Java adapter verifies its pipeline-specific inventory."""
    if not home.is_absolute() or home.resolve() != home or any(
        not (char.isascii() and (char.isalnum() or char in "/_.-")) for char in str(home)
    ):
        raise ValueError("Use a canonical absolute OCI prefix containing only ASCII letters, digits, /, _, . and -")
    if not 1 <= cpus <= 1024 or not 16777216 <= memory_bytes <= 1099511627776:
        raise ValueError("Invalid declared local executor capacity")
    launcher = home / "bin" / "exec"
    receipt = home / "RUNTIME.json"
    if not launcher.is_file() or not os.access(launcher, os.X_OK) or not receipt.is_file():
        raise PermissionError(f"Install the matching OCI userspace runtime under {home} with bin/exec and RUNTIME.json")
    if launcher.resolve() != launcher or receipt.resolve() != receipt:
        raise ValueError("OCI launcher and receipt must be regular files within the declared prefix")
    overlay = (
        "process.executor = 'local'\n"
        f"executor.cpus = {cpus}\n"
        f"executor.memory = '{memory_bytes} B'\n"
        f"process.shell = ['{launcher}', '/bin/bash', '-euo', 'pipefail']\n"
    )
    return overlay, {"name": "exec", "path": str(launcher)}, (launcher, receipt)
