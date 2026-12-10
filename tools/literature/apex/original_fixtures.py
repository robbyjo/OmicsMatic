#!/usr/bin/env python3
"""Run the original authors' pinned backward-selection and covariance-flip regression examples."""
import argparse
import json
from pathlib import Path

from install_original import SOURCE, SOURCE_SHA, unpack
from original_geuvadis import run, sha, table

FIXTURES = {
    "bkward": ("0.05", "debfb629c17d01c8f16fd4f5743482f69d5ef3110b81c1e155a1fc5281b452a8"),
    "check_joint_cov_flips": ("1e-6", "7fe86ac3962d37eee0d042a8557465ccf7de34a65a6eb93f60fdfd5386439a90"),
}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ("apex","jar","work","receipt"):
        cli.add_argument("--"+name,type=Path,required=True)
    cli.add_argument("--jar-sha256",required=True)
    a=cli.parse_args()
    assert sha(a.jar)==a.jar_sha256 and not a.receipt.exists()
    work=a.work.resolve()
    work.mkdir()
    data=unpack("lin-lab/apex", SOURCE, SOURCE_SHA, work)/"tests/data"
    result={"source_commit":SOURCE, "packaged_jar_sha256":sha(a.jar), "binary_sha256":sha(a.apex),
            "author_regression":"tests/test_meta.cpp", "fixtures":{}}
    for key,(cutoff,expected_sha) in FIXTURES.items():
        source=data/key
        cohorts=work/(key+".tsv")
        cohorts.write_text(f"study\tprefix\nfixture\t{source}\n")
        expected=Path(str(source)+".cis_meta.stepwise.tsv")
        assert sha(expected)==expected_sha
        details={}
        for backward in [False,True]:
            mode="backward" if backward else "forward"
            stem=work/(key+"-"+mode)
            run([a.apex.resolve(),"meta","--sumstats",source,"--out",stem,"--stepwise","--threads","1",
                 "--rsq","0.8","--pvalue",cutoff,"--use-marginal-pval","--weights","IVW-0",
                 *(["--backward",cutoff] if backward else [])],work/(stem.name+".direct.log"))
            flags=["--cohorts",cohorts,"--apex",a.apex.resolve(),"--pvalue",cutoff,"--rsq","0.8",
                   "--out",stem,*(["--backward"] if backward else [])]
            run(["java","-jar",a.jar.resolve(),"apex-qtl","stepwise-original",*flags],work/(stem.name+".packaged.log"))
            raw=Path(str(stem)+".cis_meta.stepwise.tsv")
            packaged=stem/"meta.cis_meta.stepwise.tsv"
            assert sha(raw)==sha(packaged)
            if backward:
                assert sha(packaged)==sha(expected)
            rows=table(packaged)
            details[mode]={"sha256":sha(raw),"rows":len(rows),"ordered_variant_ids":[r["variant"] for r in rows],
                           "exact_author_table":sha(raw)==expected_sha}
        result["fixtures"][key]=details
    a.receipt.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
