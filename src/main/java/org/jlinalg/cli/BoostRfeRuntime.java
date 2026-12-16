/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

final class BoostRfeRuntime {
    private BoostRfeRuntime() {}

    static final String CODE = """
            import hashlib, os, sys
            from importlib.metadata import version
            from pathlib import Path

            for key in ['MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:
                os.environ[key] = '1'
            n, p, baseline, floor = map(int, sys.argv[1:5])
            method = sys.argv[5]
            try:
                import numpy as np
                import pandas as pd
                import scipy.stats as stats
                import xgboost as xgb
                import shaphypetune
                from shaphypetune import BoostRFE
                from hyperopt import Trials
                versions = {'shap-hypetune':'0.2.7', 'xgboost':'1.7.6', 'shap':'0.44.1', 'hyperopt':'0.2.5',
                            'numpy':'1.26.4', 'scipy':'1.11.4', 'pandas':'2.1.4', 'scikit-learn':'1.3.2'}
                checks = {'_classes.py':'700706332db271d55abda30024a4ba7ec12c6b6a2571f2ac3c67514c47b69e63',
                          'utils.py':'54c86c1af41ace038d4fdcf2aee2341cb99376a3520eaf5054dc08871db1abb1',
                          'shaphypetune.py':'071922a4f9748c33353392461a656d90c195d432d3b4b54f33d38cd0fe9942f7'}
                for key,value in versions.items():
                    if version(key) != value:
                        raise ImportError('Require '+key+'=='+value)
                with open('versions.tsv','w') as file:
                    print('provider','version',file=file,sep='\\t')
                    for key,value in versions.items():
                        print(key,value,file=file,sep='\\t')
                    for filename,sha in checks.items():
                        if hashlib.sha256(Path(shaphypetune.__file__).with_name(filename).read_bytes()).hexdigest()!=sha:
                            raise ImportError('Install the unmodified shap-hypetune 0.2.7 wheel')
                        print(filename+'_sha256',sha,file=file,sep='\\t')
                if method=='gpu_hist':
                    xgb.XGBRegressor(n_jobs=1,n_estimators=1,tree_method='gpu_hist',gpu_id=0).fit(
                        np.arange(8).reshape(-1,1),np.arange(8))
            except Exception as ex:
                print('Check docs/literature/boostrfe/requirements.txt and CPU or CUDA availability.',str(ex))
                sys.exit(3)

            def metric(pred, dtrain):
                return 'corr', -stats.spearmanr(dtrain.get_label(),pred,nan_policy='raise')[0]

            def corr(x,y):
                value = stats.spearmanr(x,y)[0]
                return float(value) if np.isfinite(value) else 'NA'

            X = pd.DataFrame(np.fromfile('matrix.bin',dtype='>f8').astype(float).reshape(n,p))
            t = np.fromfile('targets.bin',dtype='>f8').astype(float).reshape(n,4)
            space = dict(eta=.1,max_depth=4,min_child_weight=3,n_estimators=1000,reg_alpha=64,reg_lambda=0,subsample=.5)
            device = dict(gpu_id=0) if method=='gpu_hist' else {}
            predictions = []
            held = []
            with open('models.tsv','w') as models, open('scores.tsv','w') as scores, open('ranks.tsv','w') as ranks:
                for target in ['signed','magnitude']:
                    signed = target=='signed'
                    y = pd.Series(t[:,1 if signed else 3])
                    w = pd.Series(t[:,2] if signed else np.ones(n))
                    total = 0
                    oof = np.full(n,np.nan)
                    for c in np.unique(t[:,0]).astype(int):
                        val = t[:,0]==c
                        train = ~val
                        clf = xgb.XGBRegressor(tree_method=method,n_jobs=1,**device,**space)
                        model = BoostRFE(clf,step=1,importance_type='shap_importances',n_jobs=1,verbose=0,
                                         param_grid=space,n_iter=150,min_features_to_select=floor)
                        model.fit(X.loc[train],y.loc[train],eval_set=[(X.loc[val],y.loc[val])],verbose=False,
                                  early_stopping_rounds=20,trials=Trials(),sample_weight=w.loc[train],
                                  sample_weight_eval_set=[w.loc[val]],eval_metric=metric)
                        if len(model.trials_) != 1 or not np.array_equal(model.ranking_==1,model.support_):
                            raise RuntimeError('Unexpected BoostRFE result shape or parameter grid')
                        if not np.isfinite(model.score_history_).all():
                            raise RuntimeError('Undefined validation scores. Check predictor variation in each chromosome.')
                        pred = model.predict(X)
                        total += pred
                        oof[val] = pred[val]
                        print(*model.ranking_,file=ranks,sep='\\t')
                        print(*model.score_history_,file=scores,sep='\\t')
                        print(target,c,model.support_.sum(),model.estimator_.best_iteration,
                              corr(X.loc[val,baseline],y.loc[val]),corr(pred[val],y.loc[val]),
                              corr(pred[train],y.loc[train]),file=models,sep='\\t')
                    predictions.append(total)
                    held.append(oof)
            np.savetxt('pred.tsv',np.column_stack(predictions+held),delimiter='\\t',fmt='%.17g')
            """;
}
