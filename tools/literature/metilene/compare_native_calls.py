"""Compare metilene's printed precision with native calls keyed by BED coordinates."""
import argparse
import json
import math
from pathlib import Path

def read_calls(path):
    result = {}
    for i, line in enumerate(path.read_text().splitlines(), 1):
        raw = line.split("\t")
        if len(raw) != 10:
            raise ValueError(f"{path}:{i}: expected ten columns")
        key = raw[0], int(raw[1]), int(raw[2])
        if key in result:
            raise ValueError(f"{path}:{i}: duplicate interval {key}")
        result[key] = raw
    return result

def comparison(direct_path, native_path):
    direct, native = read_calls(direct_path), read_calls(native_path)
    shared = direct.keys() & native.keys()
    fields = {name: {"mismatch": 0, "within_64_ulps_at_one": 0, "max_abs_difference": 0.0} for name in
              ("q", "difference", "CpGs", "MWU", "2D_KS", "mean_A", "mean_B")}
    first = []
    for key in sorted(shared):
        for j, (name, record) in enumerate(fields.items(), 3):
            a, b = direct[key][j], native[key][j]
            if a == "." or b == ".":
                ok = a == b
            else:
                x, y = float(a), float(b)
                delta = abs(x-y)
                if j == 4:
                    tolerance = 0.500001e-6
                elif j == 5:
                    tolerance = 0
                elif x == 0:
                    tolerance = 0
                else:
                    # Release uses five significant digits; allow half a final-place unit.
                    tolerance = .50001 * 10**(math.floor(math.log10(abs(x))) - 4)
                ok = delta <= tolerance + 2*math.ulp(x)
                if not ok and delta <= 64*math.ulp(1.0):
                    record["within_64_ulps_at_one"] += 1
                record["max_abs_difference"] = max(record["max_abs_difference"], delta)
            if not ok:
                record["mismatch"] += 1
                if len(first) < 12:
                    first.append([list(key), name, a, b])
    return {"direct_rows": len(direct), "native_rows": len(native), "shared": len(shared),
            "direct_only": len(direct.keys()-native.keys()), "native_only": len(native.keys()-direct.keys()),
            "fields": fields, "first_differences": first}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("direct", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    compare = comparison(args.direct, args.native)
    report = json.dumps(compare, indent=2, allow_nan=False)+"\n"
    if args.out:
        with args.out.open("x",encoding="utf-8") as out:
            out.write(report)
    print(report)
    raise SystemExit(int(bool(compare["native_only"] or compare["direct_only"] or compare["first_differences"])))
