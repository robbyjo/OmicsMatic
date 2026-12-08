"""Build the observed candidate-set manifest for native-versus-source validation."""
import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("release","direct","out"):
        p.add_argument("--" + option, type=Path, required=True)
    args = p.parse_args()
    data = args.release.resolve() / "testing/__kickstart_data"
    cases = {"archived-human": {"predictions": str(data / "star-fusion.fusion_candidates.final"),
                                "junctions": str(data / "hg19.Chimeric.out.junction")}}
    for sample in ("mcf7","bt474","k562","skbr3"):
        folder = args.direct.resolve() / sample
        files = {"preliminary": folder / "star-fusion.preliminary/star-fusion.fusion_candidates.preliminary",
                 "final": folder / "star-fusion.fusion_predictions.tsv"}
        for stage, pred in files.items():
            cases[sample + "-" + stage] = dict(predictions=str(pred), junctions=str(folder / "Chimeric.out.junction"))
    for case in cases.values():
        for file in case.values():
            if not Path(file).is_file(): raise FileNotFoundError(file)
    with args.out.open("x") as out:
        out.write(json.dumps(cases, indent=2) + "\n")


if __name__ == "__main__":
    main()
