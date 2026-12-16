"""Audit the public coTWAS CIS prediction weights and matched EpiXcan models."""
import argparse
import hashlib
import json
import sqlite3
import statistics
from pathlib import Path


def summarize(path):
    with sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) as db:
        assert db.execute("pragma integrity_check").fetchone() == ("ok",)
        data = db.execute('select gene, "n.snps.in.model", "pred.perf.R2", "pred.perf.pval", '
                          'alpha, best_lambda from extra').fetchall()
        sizes = dict(db.execute("select gene,count(*) from weights group by gene"))
        assert len(data) == len(set(g[0] for g in data))
        assert set(sizes) == {g[0] for g in data}
        measures = dict(weights=sum(sizes.values()), models=len(sizes),
                        model_snp_count_disagreements=sum(sizes[g]!=k for g,k,*_ in data))
        if path.name.startswith("CIS_"):
            sql = ("select sum(pos<gene_start-1000000 or pos>gene_end+1000000), "
                   "sum(abs(distTSS)>1000000), sum(weight=0), sum(weight is null), "
                   "sum(alpha!=.5 or alpha is null) from weights")
            outside_gene, far_tss, zero, absent, alpha_other = db.execute(sql).fetchone()
            measures.update(outside_gene_body_plus_1Mb=outside_gene, beyond_1Mb_from_TSS=far_tss,
                            zero_weights=zero, null_weights=absent, weight_alpha_other_than_half=alpha_other,
                            library_alpha_other_than_half=sum(x[4]!=.5 for x in data),
                            model_lambda_not_positive=sum(x[5] is None or x[5]<=0 for x in data),
                            reported_R2_min=min(x[2] for x in data), reported_p_max=max(x[3] for x in data))
        measures["mean_recorded_pred_perf_R2"] = statistics.mean(row[2] for row in data)
        measures["source_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        measures["source_bytes"] = path.stat().st_size
        return measures, {row[0]: row[2] for row in data}


def audit(directory):
    fig = {"CN":1558, "dACC":1569, "DLPFC":1562, "HP":1736, "sACC":1193}
    result, matched, union, model_instances = {}, {}, set(), 0
    for region in ["AMY", *fig]:
        cis, scores = summarize(directory / ("CIS_" + region + ".db"))
        result[region] = {"CIS":cis}
        union.update(scores)
        model_instances += len(scores)
        if region in fig:
            epi, other = summarize(directory / ("EpiXcan_" + region + ".db"))
            result[region]["EpiXcan"] = epi
            common = set(scores) & set(other)
            matched[region] = dict(shared_models=len(common), only_cis=len(scores.keys()-other.keys()),
                                   only_epixcan=len(other.keys()-scores.keys()),
                                   recorded_cis_greater=sum(scores[g]>other[g] for g in common),
                                   recorded_epixcan_greater=sum(scores[g]<other[g] for g in common),
                                   recorded_equal=sum(scores[g]==other[g] for g in common),
                                   paper_Figure2b_cis_better=fig[region])
    return dict(zenodo_release=18936827, doi="10.5281/zenodo.18936827", cis_regions=len(result),
                cis_gene_region_models=model_instances, cis_unique_genes=len(union),
                cis_weight_rows=sum(x["CIS"]["weights"] for x in result.values()),
                compared_regions=list(fig), tissues=result, matched_gene_comparison=matched,
                five_tissue_mean_of_tissue_means={kind:statistics.mean(
                    result[region][kind]["mean_recorded_pred_perf_R2"] for region in fig)
                    for kind in ("CIS", "EpiXcan")},
                manuscript_mean_adjusted_R2={"CIS":0.140,"EpiXcan":0.153},
                source_field="pred.perf.R2; the release does not label this field adjusted R-squared")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database_directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.database_directory), indent=2, allow_nan=False))
