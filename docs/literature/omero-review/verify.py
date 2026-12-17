"""Compare native linear previews with released OME channel parsing and quantization."""
import argparse
import ast
import csv
import hashlib
import json
import logging
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, __version__ as pillow_version

RENDERER = "7c2c8a90e951c0eaca2a89cb307c9e1905a45117"
WEB = "deb1d5ed9dded9474deca991ac261c12006b640e"
PINS = {
    "views.py": "78ae1a39ccea70c003e21903bab1b255102f450cd168b712d4f74697f087a56a",
    "Quantization_8_16_bit.java": "91e7bbf3a2031578ae6aa83ce8fbe00391fb9c30ace8d6cbb3a464fbba7cdab0",
    "QuantumStrategy.java": "1bf72159f85c42cba2ab4c1b5f6e4ce12a508882091f26282296fc4478875951",
    "RenderHSBRegionTask.java": "68d6cc4db58d9703a52e724806fc7cb657d252f5fba82cfeecebdffb78843b9b",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def parser(source):
    # Execute only the channel splitter, without importing the web app or connecting to a server.
    tree = ast.parse((source / "views.py").read_bytes())
    node, = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == "_split_channel_info"]
    ns = {"logger": logging.getLogger("offline")}
    exec(compile(ast.Module(body=[node], type_ignores=[]), "views.py", "exec"), ns)
    return ns[node.name]


def quantizer(args, root):
    # Compile the unchanged released quantizer. Supply only its data model, configured
    # superclass and identity map for one linear, noise-reduction-off, full-range case.
    support = {
        "Pixels": """package ome.model.core;
            public record Pixels(int max, int low, int high) {}""",
        "QuantumDef": """package ome.model.display;
            public class QuantumDef {
                public Integer getCdStart(){return 0;}
                public Integer getCdEnd(){return 255;}
                public Integer getBitResolution(){return 255;}
            }""",
        "QuantumStrategy": """package omeis.providers.re.quantum;
            import ome.model.core.Pixels;
            import ome.model.display.QuantumDef;
            class QuantizationException extends Exception {}
            class PolynomialMap {double transform(double value,double coefficient){return value;}}
            abstract class QuantumStrategy {
                final int MIN=0, MAX=255, MAX_SIZE_LUT=65536, DECILE=10;
                final PolynomialMap valueMapper=new PolynomialMap();
                final Pixels p;
                final QuantumDef qDef;
                QuantumStrategy(QuantumDef q, Pixels p){this.qDef=q;this.p=p;}
                double getGlobalMin(){return 0;}
                double getGlobalMax(){return p.max();}
                double getOriginalGlobalMin(){return 0;}
                double getOriginalGlobalMax(){return p.max();}
                double getPixelsTypeMin(){return 0;}
                double getPixelsTypeMax(){return p.max();}
                double getWindowStart(){return p.low();}
                double getWindowEnd(){return p.high();}
                double getCurveCoefficient(){return 1;}
                boolean getNoiseReduction(){return false;}
                protected abstract void onWindowChange();
                public abstract int quantize(double v) throws QuantizationException;
            }""",
        "Reference": """package omeis.providers.re.quantum;
            import ome.model.core.Pixels;
            import ome.model.display.QuantumDef;
            public class Reference {
                public static void main(String[] args) throws Exception {
                    int max=Integer.parseInt(args[0]);
                    var pix=new Pixels(max,Integer.parseInt(args[1]),Integer.parseInt(args[2]));
                    var original=new Quantization_8_16_bit(new QuantumDef(),pix);
                    original.onWindowChange();
                    byte[] values=new byte[max+1];
                    for(int i=0;i<=max;i++) values[i]=(byte)original.quantize(i);
                    System.out.write(values);
                    System.out.flush();
                }
            }"""
    }
    files = [args.source / "Quantization_8_16_bit.java"]
    for name, content in support.items():
        path = root / (name + ".java")
        path.write_text(content, encoding="utf-8")
        files.append(path)
    subprocess.run([args.java.with_name("javac" + args.java.suffix), "--release", "17",
                    "-encoding", "UTF-8", "-d", root, *files], check=True, timeout=60, cwd=root)

    def lut(bits, bounds):
        command = [args.java, "-cp", root, "omeis.providers.re.quantum.Reference",
                   str(2**bits - 1), *(str(int(x)) for x in bounds)]
        values = subprocess.check_output(command, cwd=root, timeout=30)
        check(len(values) == 2**bits, "incomplete reference")
        return np.frombuffer(values, dtype=np.uint8)
    return lut


def run(args, root, name, table, spec, extra=(), code=0):
    out = root / name
    cmd = [args.java, "-jar", args.jar, "omero-review", "render", "--input", table,
           "--channels", spec, "--out", out, "--no-config", "--no-log", *extra]
    proc = subprocess.run(cmd, cwd=root, timeout=90, capture_output=True)
    check(proc.returncode == code, (name, proc.returncode, proc.stderr[-1000:]))
    status = json.loads((out / "analysis-status.json").read_bytes())
    check(status["exit_code"] == code, status)
    if code:
        marker = "SKIP3" if code == 3 else "FAIL2"
        check(marker in (out / "WARNINGS.md").read_text(encoding="utf8")
              and marker.encode() in proc.stderr and not list(out.glob("*.png"))
              and not (out / "channels.tsv").exists(), name)
    return out


def compare(args, root, bits, spec, parse, lut, crop=False):
    size = 1 << (bits // 2)
    raw = np.arange(size * size, dtype=np.uint16 if bits == 16 else np.uint8).reshape(size, size)
    stack = {1: raw, 2: np.flipud(raw), 3: raw.T}
    name = "u" + str(bits) + ("_roi" if crop else "")
    table = root / (name + ".tsv")
    data = "channel\tz\tt\tpath\n1\t1\t0\tunselected.png\n"
    files = {}
    for channel, array in stack.items():
        file = root / (name + str(channel) + (".tif" if channel == 2 else ".png"))
        files[channel] = file
        Image.fromarray(array).save(file)
        data += f"{channel}\t1\t2\t{file.name}\n"
    table.write_text(data, encoding="utf8")
    extra = ["--z", "1", "--t", "2"]
    box = (3, 2, 9, 7) if crop else (0, 0, size, size)
    x, y, width, height = box
    if crop:
        extra += ["--region", ",".join(map(str, box))]
    out = run(args, root, name, table, spec, extra)
    with (out / "channels.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    expected = np.zeros((height, width, 3), dtype=np.int32)
    active = []
    for channel, bounds, color in zip(*parse(spec), strict=True):
        if channel < 0:
            continue
        row = rows[len(active)]
        active.append(channel)
        a, b = map(int, bounds)
        values = stack[channel][y:y+height, x:x+width]
        names = "channel z t start end bits x y width height minimum maximum at_or_below_start at_or_above_end"
        check([int(row[k]) for k in names.split()] ==
              [channel, 1, 2, a, b, bits, *box, values.min(), values.max(),
               (values <= a).sum(), (values >= b).sum()], row)
        check(row["color"] == color and float(row["mean"]) == values.mean()
              and sha(files[channel]) == row["sha256"], row)
        # Independent vectorized opaque arithmetic corresponding to the release's
        # RenderHSBRegionTask general RGB path, without LUT recoloring or masks.
        rgb = np.frombuffer(bytes.fromhex(color), dtype=np.uint8) / 255.0
        contribution = (lut(bits, bounds)[values, None] * rgb).astype(np.uint8)
        expected += contribution
        with Image.open(out / row["preview"]) as image:
            np.testing.assert_array_equal(np.asarray(image), contribution)
    check(len(active) == len(rows) and len(list(out.glob("channel-*.png"))) == len(active), active)
    with Image.open(out / "composite.png") as image:
        np.testing.assert_array_equal(np.asarray(image), np.minimum(expected, 255))
    return {"rendered_pixels": width * height, "active_channels": active, "spec": spec,
            "saturated_components": int((expected > 255).sum()), "max_component_error": 0}


def main():
    p = argparse.ArgumentParser()
    for option in ["java", "jar", "source", "out"]:
        p.add_argument("--" + option, type=lambda x: Path(x).absolute(), required=True)
    args = p.parse_args()
    check(not args.out.exists(), "choose a new --out JSON file")
    for name, digest in PINS.items():
        check(sha(args.source / name) == digest, name + " release hash mismatch")
    result = {"jar_sha256": sha(args.jar), "web": WEB, "renderer": RENDERER,
              "source_sha256": PINS, "numpy": np.__version__, "pillow": pillow_version,
              "reference": "original _split_channel_info and Quantization_8_16_bit with fixed linear settings, independent NumPy blending"}
    with tempfile.TemporaryDirectory(dir=args.source) as temp:
        root = Path(temp)
        split, lut = parser(args.source), quantizer(args, root)
        a = "1|0:255$FFFFFF,2|10:110$FF0080,3|7:233$aabbcc,-4|0:50$00FFFF"
        b = "3|0:65535$FFFFFF,1|170:5120$EF4980,2|201:53000$98bb17,-4|0:9$FFFFFF"
        result["cases"] = [compare(args, root, 8, a, split, lut),
                           compare(args, root, 16, b, split, lut),
                           compare(args, root, 8, a, split, lut, crop=True)]
        run(args, root, "missing", root / "missing.tsv", a, code=3)
        run(args, root, "invalid", root / "u8.tsv", "1|5:5$FFFF00", code=2)
        run(args, root, "absent", root / "u8.tsv", a, code=3)
        result["diagnostics"] = {"missing_input": 3, "empty_window": 2, "absent_plane": 3}
    check(sha(args.jar) == result["jar_sha256"], "JAR changed during verification")
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("PASS. Released parser, quantizer, three synthetic renders and skip/failure diagnostics.")


if __name__ == "__main__":
    main()
