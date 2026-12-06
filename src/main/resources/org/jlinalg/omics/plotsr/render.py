"""Execute the installed plotsr v1.0.0 CLI and record the original software identity."""
import hashlib
import importlib
import json
from pathlib import Path
import sys

SOURCE = "ce7641710f2f76ee6c09e1502a796a17b583f06f"
PINS = {
    "__init__.py": "27e8febb48ada44153ea2add9969a2c50a9831a74d9755fdd53c549a888b1cc2",
    "scripts/func.py": "3a68f58b4817a70da7063722bc9e512f123c747046326653c97d41b4ebbd6ec1",
    "scripts/plotsr.py": "21d40ea5ea6c4e6b4f95d723f328447a9f339621557d4c4f130eaee4de89045e",
}


def main(stage, argv):
    try:
        import plotsr
        root = Path(plotsr.__file__).parent
        observed = {name: hashlib.sha256((root / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                    for name in PINS}
        if plotsr.__version__ != "1.0.0" or observed != PINS:
            raise ValueError("The installed package differs from the original plotsr 1.0.0 source")
        versions = {name: importlib.import_module(name).__version__ for name in ("numpy", "pandas", "matplotlib")}
        from plotsr.scripts.plotsr import main as original
    except (ImportError, OSError, AttributeError, ValueError) as exc:
        print("SKIP3. Use --python with the documented plotsr 1.0.0 environment: " + str(exc), file=sys.stderr)
        return 3
    (stage / "runtime.json").write_text(json.dumps(dict(version=plotsr.__version__, commit=SOURCE,
        source_sha256_lf=observed, python=sys.version, executable=sys.executable, dependencies=versions),
        indent=2) + "\n", encoding="utf-8")
    try:
        original(argv)
    except ModuleNotFoundError as exc:
        print("SKIP3. Install the missing plotsr runtime dependency in the selected environment: " + str(exc), file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), sys.argv[2:]))
