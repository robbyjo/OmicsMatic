"""Capture the unmodified 0.4.11 classifier's feature-to-cycle selections during an ordinary manifest run."""
import argparse
import json
from pathlib import Path
import runpy
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--script", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--add-chr-tag", action="store_true")
    args = parser.parse_args()
    script = args.script.resolve()
    selections = {}
    def returned(frame, event, arg):
        if event != "return":
            return returned
        values = frame.f_locals
        if "other_class_c_inds" not in values:
            return None
        globals_ = frame.f_globals
        sample, number = globals_["sName"], globals_["ampN"]
        key = sample + "_" + number
        sets = {}
        def record(name, included, excluded=()):
            sets[name] = {"include": sorted(i + 1 for i in included), "exclude": sorted(i + 1 for i in excluded)}
        clusters = values["ecIndexClusters"]
        if values["ecAmpliconCount"] == 1 and not clusters:
            record("ecDNA_1", range(len(values["cycleList"])))
        for i, cluster in enumerate(clusters, 1):
            record("ecDNA_" + str(i), cluster, values["bfb_cycle_inds"] if values["bfbStat"] else ())
        if values["bfbStat"]:
            record("BFB_1", values["bfb_cycle_inds"])
        if not values["bfbStat"] and not values["ecStat"] and values["ampClass"] != "No amp/Invalid":
            record(values["ampClass"] + "_1", values["other_class_c_inds"])
        measures = values["AMP_dvaluesDict"]
        selections[key] = dict(features=sets, whole=[float(measures[n]) for n in
                              ("Amp_entropy","Amp_decomp_entropy","Amp_nseg_entropy")])
        return None

    def called(frame, event, arg):
        if event == "call" and frame.f_code.co_name == "run_classification" and frame.f_code.co_filename == str(script):
            frame.f_trace_lines = False
            return returned
        return None

    sys.path.insert(0, str(script.parent))
    sys.argv = [str(script), "-i", str(args.manifest.resolve()), "--ref", args.reference, "-o",
                str(args.prefix.resolve()), "--verbose_classification", "--report_complexity"]
    if args.add_chr_tag:
        sys.argv.append("--add_chr_tag")
    sys.settrace(called)
    try:
        runpy.run_path(str(script), run_name="__main__")
    finally:
        sys.settrace(None)
    args.prefix.with_suffix(".selections.json").write_text(json.dumps(selections, sort_keys=True) + "\n")

if __name__ == "__main__":
    main()
