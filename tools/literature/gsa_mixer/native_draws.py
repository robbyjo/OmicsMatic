"""Observe the per-SNP h² draws used by the original gene-set calculation, without changing them."""
import argparse
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--command", required=True, type=Path, help="Original one-line command receipt with argv")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    saved = json.loads(args.command.read_text().splitlines()[-1])["argv"]
    script = Path(saved[1])
    assert script.name == "mixer.py" and saved[2] == "plsa" and "--go-file-test" in saved
    argv = saved[2:]
    argv[argv.index("--out") + 1] = str(args.out/"model")
    sys.path.insert(0, str(script.parent))
    import mixer.cli as original
    calculate = original.compute_geneset_enrichment
    captured = {}
    posterior_count = None

    def observe(go_file_test, settings, excluded, libraries, params, baseline, calc_loglike_diff=False):
        nonlocal posterior_count
        if go_file_test != settings.go_file_test or len(params) < 2:
            return calculate(go_file_test, settings, excluded, libraries, params, baseline, calc_loglike_diff)
        cls = type(params[0])
        original_find = cls.find_annot_h2
        # The first parameter is the point estimate; subsequent parameters are the original posterior draws.
        ids = {id(param): i for i, param in enumerate(params)}
        assert len(ids) == len(params)
        posterior_count = len(params)-1

        def inspect(param, annomat=None):
            value = original_find(param, annomat)
            draw = ids[id(param)]
            if draw:
                chroms = np.unique(param._libbgmg.chrnumvec)
                assert len(chroms) == 1
                key = (int(chroms[0]), draw)
                assert key not in captured
                captured[key] = param.find_h2_vec().flatten().copy()
            return value

        cls.find_annot_h2 = inspect
        try:
            return calculate(go_file_test, settings, excluded, libraries, params, baseline, calc_loglike_diff)
        finally:
            cls.find_annot_h2 = original_find

    original.compute_geneset_enrichment = observe
    sys.argv = [str(script)] + argv
    runpy.run_path(str(script), run_name="__main__")
    assert captured and posterior_count
    with gzip.open(args.out/"draws.tsv.gz","wt") as output:
        output.write("SNP\t" + "\t".join("draw_"+str(i) for i in range(1,posterior_count+1)) + "\n")
        # Same chromosome order as the original model's exported SNP table.
        model = json.loads((args.out/"model.json").read_bytes())
        chromosomes = [int(x) for x in model["options"]["chr2use"]]
        bins = model["options"]["bim_file"]
        for chrom in chromosomes:
            bim = Path(bins.replace("@",str(chrom)))
            snps = [line.split()[1] for line in bim.read_text().splitlines() if line.strip()]
            values = np.column_stack([captured[(chrom,i)] for i in range(1,posterior_count+1)])
            assert len(snps) == values.shape[0]
            for snp, row in zip(snps,values):
                output.write(snp + "\t" + "\t".join(format(float(x),".10g") for x in row) + "\n")
    print(f"Captured {posterior_count} original per-SNP h2 draws on {len(chromosomes)} chromosomes")


if __name__ == "__main__":
    main()
