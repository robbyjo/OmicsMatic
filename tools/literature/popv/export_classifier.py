"""Export numerical parameters from your own fitted popV RF or calibrated LinearSVC."""
import argparse
import gzip
import json
import os
from numbers import Integral
from pathlib import Path
import pickle
import tempfile


def export_model(estimator, features, class_labels=None):
    from sklearn.calibration import CalibratedClassifierCV
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.svm import LinearSVC

    classes=list(estimator.classes_)
    if class_labels is None:
        if not all(isinstance(x,str) for x in classes):
            raise ValueError("Integer-coded notebook models need the fitted categorical axis via --class-labels")
        names=classes
    else:
        categories=list(class_labels)
        if (not all(isinstance(x,str) and x for x in categories) or len(set(categories))!=len(categories)
                or not all(isinstance(code,Integral) and not isinstance(code,bool) and 0<=code<len(categories) for code in classes)):
            raise ValueError("Supply the complete original ordered category names for all fitted integer codes")
        names=[categories[int(code)] for code in classes]
    if len(features)!=len(set(features)) or not all(isinstance(x,str) and x for x in features):
        raise ValueError("Supply the fitted, unique expression feature names in original order")
    out=dict(format="omicsmatic.popv.classifier.v1",features=list(features),classes=names)
    if class_labels is not None:out["class_codes"]=[int(code) for code in classes]
    if isinstance(estimator,CalibratedClassifierCV):
        out.update(kind="svm",folds=[])
        for fold in estimator.calibrated_classifiers_:
            base=getattr(fold,"estimator",None)
            if base is None:
                base=fold.base_estimator
            if not isinstance(base,LinearSVC) or list(fold.classes)!=classes:
                raise ValueError("Expected a popV LinearSVC fold with the complete original class axis")
            # sklearn zips fold-local class indices with decision columns. A binary
            # local estimator supplies one margin even in a multiclass ensemble.
            rows=base.coef_.shape[0]
            if len(fold.calibrators)!=rows or any(code not in classes for code in base.classes_):
                raise ValueError("Cannot map calibrated decision columns to fitted classes")
            indices=[classes.index(code) for code in base.classes_[:rows]]
            if len(classes)==2:indices=[i+1 for i in indices]
            if fold.method!="sigmoid" or base.coef_.shape[1]!=len(features):
                raise ValueError("Supply the fitted sigmoid-calibrated popV SVM and its feature names")
            out["folds"].append(dict(coefficients=base.coef_.tolist(),class_indices=indices,intercept=base.intercept_.tolist(),
                                     a=[float(c.a_) for c in fold.calibrators],b=[float(c.b_) for c in fold.calibrators]))
    elif isinstance(estimator,RandomForestClassifier):
        if estimator.n_outputs_!=1 or estimator.n_features_in_!=len(features):
            raise ValueError("Expected single-output popV forest fitted on the provided features")
        out.update(kind="rf",trees=[])
        for estimator_tree in estimator.estimators_:
            tree=estimator_tree.tree_
            out["trees"].append(dict(left=tree.children_left.tolist(),right=tree.children_right.tolist(),
                feature=tree.feature.tolist(),threshold=tree.threshold.tolist(),
                leaf=[tree.value[i,0].tolist() if j==-1 else None for i,j in enumerate(tree.children_left)]))
    else:
        raise ValueError("Supply a fitted popV RandomForestClassifier or sigmoid-calibrated LinearSVC")
    return out


def save(model, path):
    path=Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        tmp=Path(f.name)
    try:
        op=gzip.open if path.suffix==".gz" else open
        with op(tmp,"wt",encoding="utf-8") as fout:
            json.dump(model,fout,allow_nan=False,separators=(",",":"))
            fout.write("\n")
        os.link(tmp,path)
    finally:
        tmp.unlink()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trusted-pickle",type=Path,required=True,help="Only load a model trained by you or obtained from a trusted source")
    parser.add_argument("--features",type=Path,required=True,help="One original feature name per line, in fitted order, without a header")
    parser.add_argument("--class-labels",type=Path,help="For integer-coded notebook models, one fitted categorical label per line, indexed from zero")
    parser.add_argument("--out",type=Path,required=True,help="New .json or .json.gz file")
    args=parser.parse_args()
    with args.trusted_pickle.open("rb") as f:
        model=pickle.load(f)
    categories=args.class_labels.read_text().splitlines() if args.class_labels is not None else None
    save(export_model(model,args.features.read_text().splitlines(),class_labels=categories),args.out)
