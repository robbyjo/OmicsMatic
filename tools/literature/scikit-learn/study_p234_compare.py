"""Compare actual full-SVD PyPI scikit-learn 1.3.2 PCA with the P234 deposited PC phenotypes."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import sklearn
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression


def read_matrix(path):
    with path.open(encoding="utf8", newline="") as stream:
        table = csv.reader(stream,delimiter="\t")
        head = next(table)
        data = list(table)
    return head[1:], [r[0] for r in data], np.asarray([r[1:] for r in data], dtype=np.float64)


def write_matrix(path, label, rows, columns, values):
    with path.open("w",encoding="utf8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow([label,*columns])
        for name, vector in zip(rows,values,strict=True):
            writer.writerow([name,*(format(float(x),".17g") for x in vector)])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels",type=Path,required=True)
    parser.add_argument("--covariates",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if sklearn.__version__!="1.3.2":
        raise ValueError("Run the original PCA comparator with scikit-learn 1.3.2.")
    cohort=json.loads((args.panels/"panels.json").read_text())
    all_samples,covariate_ids,raw_covariates=read_matrix(args.covariates)
    assert len(all_samples)==len(set(all_samples)) and len(covariate_ids)==len(set(covariate_ids))
    design=raw_covariates.T
    if not np.allclose(design[:,0],1):
        design=np.column_stack([np.ones(len(all_samples)),design])
    args.out.mkdir(parents=True,exist_ok=False)
    records=[]; per_axis=[]; errors=[]
    for case in cohort["panels"]:
        panel=case["panel"]
        root=args.panels/panel
        try:
            assert digest(root/"matrix.tsv")==case["matrix_sha256"] and digest(root/"deposited-pcs.tsv")==case["pc_matrix_sha256"]
            features,samples,expr=read_matrix(root/"matrix.tsv")
            axes,pc_samples,published=read_matrix(root/"deposited-pcs.tsv")
            assert samples==all_samples==pc_samples and features==case["gene_order"]
            assert expr.shape==published.shape==(len(samples),len(features))
            model=PCA()
            scores=model.fit_transform(expr)
            assert model._fit_svd_solver=="full" and model.whiten is False and np.isfinite(scores).all()
            # One multiresponse least-squares fit uses the identical covariate design for each PC.
            # The authors' function fits one LinearRegression(fit_intercept=False) for each PC.
            reg=LinearRegression(fit_intercept=False).fit(design,scores)
            residual=scores-reg.predict(design);residual-=residual.mean(axis=0)
            if case["source_cluster_ordinal"]==1:
                singles=np.column_stack([scores[:,j]-LinearRegression(fit_intercept=False).fit(design,scores[:,j]).predict(design)
                                        for j in range(scores.shape[1])])
                np.testing.assert_allclose(residual,singles-singles.mean(axis=0),rtol=1e-11,atol=1e-13)
            norms=np.linalg.norm(residual,axis=0);pop_sd=residual.std(axis=0)
            assert (norms>0).all() and (pop_sd>0).all()
            source_scaled=residual/pop_sd
            unit_length=residual/norms
            out=args.out/panel;out.mkdir()
            write_matrix(out/"direct-scores.tsv","sample",samples,axes,scores)
            # Store all program outputs needed for independent numerical comparison without repeating expression.
            np.savez_compressed(out/"source.npz",mean=model.mean_,components=model.components_,singular_values=model.singular_values_,
                                explained_variance=model.explained_variance_,explained_variance_ratio=model.explained_variance_ratio_)
            for j,axis in enumerate(axes):
                actual=published[:,j]
                raw_r=float(np.corrcoef(scores[:,j],actual)[0,1])
                final_r=float(np.corrcoef(unit_length[:,j],actual)[0,1])
                multiplier=1 if final_r>=0 else -1
                per_axis.append(dict(panel=panel,axis=axis,raw_signed_correlation=raw_r,
                    postprojection_signed_correlation=final_r,published_l2_norm=float(np.linalg.norm(actual)),
                    raw_absolute_difference=float(np.max(np.abs(scores[:,j]-actual))),
                    source_population_sd_absolute_difference=float(np.max(np.abs(source_scaled[:,j]-actual))),
                    l2_absolute_difference=float(np.max(np.abs(unit_length[:,j]-actual))),
                    sign_aligned_l2_absolute_difference=float(np.max(np.abs(multiplier*unit_length[:,j]-actual)))))
            records.append({"panel":panel,"axes":len(axes),"score_sha256":digest(out/"direct-scores.tsv"),
                            "statistics_sha256":digest(out/"source.npz")})
        except Exception as issue:
            errors.append({"panel":panel,"error":type(issue).__name__+": "+str(issue)})
    if not per_axis:raise RuntimeError("No comparable study PC axes")
    with (args.out/"axis-comparisons.tsv").open("w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(per_axis[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(per_axis)
    metrics={}
    for field in list(per_axis[0])[2:]:
        values=np.asarray([r[field] for r in per_axis]);assert np.isfinite(values).all()
        metrics[field]={"min":float(np.min(values)),"max":float(np.max(values)),"median":float(np.median(values))}
    summary={"status":"passed" if not errors else "partial-comparison","tissue":cohort["tissue"],"sklearn":sklearn.__version__,
             "numpy":np.__version__,"solver":"full","whiten":False,"sample_count":len(all_samples),"input_clusters":len(cohort["panels"]),
             "completed_clusters":len(records),"input_axes":sum(c["gene_count"] for c in cohort["panels"]),"completed_axes":len(per_axis),
             "compared_sample_axis_values":len(all_samples)*len(per_axis),"source_covariates":len(covariate_ids),
             "design_columns_including_intercept":design.shape[1],"covariate_design_rank":int(np.linalg.matrix_rank(design)),
             "positive_axis_correlations":sum(r["postprojection_signed_correlation"]>0 for r in per_axis),
             "negative_axis_correlations":sum(r["postprojection_signed_correlation"]<0 for r in per_axis),
             "axes_absolute_correlation_ge_0_99999":sum(abs(r["postprojection_signed_correlation"])>=.99999 for r in per_axis),
             "axes_native_sign_l2_max_abs_error_le_1e_6":sum(r["l2_absolute_difference"]<=1e-6 for r in per_axis),
             "axes_sign_aligned_l2_max_abs_error_le_1e_6":sum(r["sign_aligned_l2_absolute_difference"]<=1e-6 for r in per_axis),
             "all_source_ids_and_order_matched":True,"sample_order_sha256":cohort["sample_order_sha256"],
             "covariate_member_sha256":digest(args.covariates),"panel_order_and_inputs_sha256":digest(args.panels/"index.tsv"),
             "axis_table_sha256":digest(args.out/"axis-comparisons.tsv"),"metrics":metrics,"exclusions_or_errors":errors}
    (args.out/"original-file-index.json").write_text(json.dumps(records,indent=2)+"\n")
    (args.out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    if errors:raise SystemExit(2)


if __name__=="__main__":
    main()
