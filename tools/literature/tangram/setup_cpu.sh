#!/usr/bin/env bash
# Isolated Tangram 1.0.3 overlay on the qualified Scanpy 1.9.8 Python 3.8 environment.
set -euo pipefail
umask 077
base="${1:?Pass the existing Python 3.8 executable containing Scanpy 1.9.8}"
prefix="${2:?Pass a new dedicated runtime path}"
work="${3:?Pass an empty private download directory}"
mkdir -p "$work"
base_site="$("$base" -c 'from pathlib import Path; import sys,scanpy,anndata; assert sys.version_info[:2]==(3,8) and scanpy.__version__=="1.9.8" and anndata.__version__=="0.9.2"; print(Path(scanpy.__file__).resolve().parents[1])')"
test ! -e "$prefix"
"$base" -m venv "$prefix"
py="$prefix/bin/python"
site="$("$py" -c 'import sysconfig;print(sysconfig.get_path("purelib"))')"
printf '%s\n' "$base_site" > "$site/omicsmatic_scanpy.pth"
tg=tangram_sc-1.0.3-py3-none-any.whl
torch=torch-1.13.1+cpu-cp38-cp38-linux_x86_64.whl
curl -fsSL --retry 3 "https://files.pythonhosted.org/packages/74/56/8dcb577969a5805f65f098d3b2599dcf1337802f2cd1887c019124a48803/$tg" -o "$work/$tg"
curl -fsSL --retry 3 "https://download-r2.pytorch.org/whl/cpu/torch-1.13.1%2Bcpu-cp38-cp38-linux_x86_64.whl" -o "$work/$torch"
(cd "$work" && printf '%s  %s\n' 15e0dd3fb966f5b812d24a8a7a0e6bafc5a34392ca13c67d222edcdb97331681 "$tg" 4a8b84834eb12b3428c24e9f264c9bd6a2cf449fffc191374e7dbb2b950fc6d7 "$torch" | sha256sum -c -)
"$py" -m pip install --no-index --no-cache-dir --no-deps "$work/$tg" "$work/$torch"
"$py" - <<'PY'
import hashlib, importlib.metadata as md, torch, tangram
from pathlib import Path
d = md.distribution("tangram-sc")
p = next(d.locate_file(f) for f in d.files if str(f).endswith(".dist-info/LICENSE.md"))
assert hashlib.sha256(Path(p).read_bytes()).hexdigest() == "576da33f78a74fe966fdda80b6f8aaa2eafdc2ff0dd856b393e37f5ade1a98f6"
assert d.version == "1.0.3" and torch.__version__ == "1.13.1+cpu"
print("Tangram", d.version, "PyTorch", torch.__version__, "license", Path(p).read_text().splitlines()[0])
PY
