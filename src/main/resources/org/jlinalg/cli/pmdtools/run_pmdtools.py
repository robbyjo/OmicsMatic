# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a byte-verified PMDtools source file under its supported interpreter."""
from __future__ import print_function

import os
import runpy
import sys

edition, script = sys.argv[1:3]
major, minor = sys.version_info[:2]
if edition == "tag" and major != 3:
    sys.stderr.write("SKIP3. Select a Python 3 interpreter with --python for the 0.60 release tag.\n")
    sys.exit(3)
if edition == "paper-link" and (major, minor) != (2, 7):
    sys.stderr.write("SKIP3. Select Python 2.7 or PyPy2 with --python for the publication-date script.\n")
    sys.exit(3)

with open("python-version.txt", "w") as version:
    version.write(sys.version.split()[0])

# The upstream module opens /dev/null at startup. On Windows, map only that
# literal name to the operating system's null device without changing the script.
def platform_open(name, *args, **kwargs):
    if name == "/dev/null" and os.name == "nt":
        name = os.devnull
    return open(name, *args, **kwargs)

sys.argv = [script] + sys.argv[3:]
runpy.run_path(script, init_globals={"open": platform_open}, run_name="__main__")
