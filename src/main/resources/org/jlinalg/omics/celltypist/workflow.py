"""Original CPU training/annotation caller; source packages remain unmodified."""
from pathlib import Path
import hashlib,json,shutil,sys,traceback,warnings

def pin(p):
    h=hashlib.sha256();n=0
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b);n+=len(b)
    return dict(bytes=n,sha256=h.hexdigest())

def put(p,value):
    def scalar(x):
        if type(x).__module__.startswith('numpy') and hasattr(x,'item'):return x.item()
        raise TypeError('Unserializable scientific value '+str(type(x)))
    raw=(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False,default=scalar)+'\n').encode('utf-8')
    with Path(p).open('xb') as f:f.write(raw)

def run(root):
    import numpy as np,pandas as pd,anndata as ad,celltypist
    from celltypist.classifier import Classifier
    from celltypist.models import Model
    from sklearn.exceptions import ConvergenceWarning
    import matplotlib.pyplot as plt
    request=json.loads((root/'effective-request.json').read_bytes());assert celltypist.__version__==request['edition']
    input_files={p.name:pin(p) for p in (root/'inputs').iterdir()}
    out=root/'source';out.mkdir();diagnostics=[]
    def capture(stage,call):
        try:
            with warnings.catch_warnings(record=True) as found:
                warnings.simplefilter('always');value=call()
        finally:
            notes=[dict(stage=stage,category=w.category.__name__,message=str(w.message),filename=w.filename,line=w.lineno) for w in found]
            diagnostics.extend(notes);put(out/(stage+'-warnings.json'),notes)
        return value,[w for w in found if issubclass(w.category,(ConvergenceWarning,RuntimeWarning))]
    def binary(p,v):
        a=np.asarray(v,dtype='<f8',order='C')
        if not np.all(np.isfinite(a)):raise ArithmeticError('Nonfinite original numeric export; no NaN/Inf repair')
        if a.nbytes>request['maximum_array_bytes']:raise MemoryError('Complete numeric export exceeds maximum_array_bytes; no prefix exported')
        a.tofile(p);return dict(shape=list(a.shape),storage='IEEE754_FLOAT64_LE',identity=pin(p))
    def strings(values,name):
        values=list(values)
        if not all(isinstance(x,str) for x in values):raise TypeError('Native comparison requires original string '+name+'; no identifier/label conversion')
        return values
    def finite_matrix(a,name):
        values=a.data if hasattr(a,'tocsr') else np.asarray(a)
        if not np.all(np.isfinite(values)):raise ArithmeticError('Nonfinite '+name+'; no repair')
    if request['operation']=='TRAIN_ANNOTATE':
        train=ad.read_h5ad(root/'inputs/train.h5ad');finite_matrix(train.X,'training expression')
        if not train.obs_names.is_unique or not train.var_names.is_unique:raise ValueError('Duplicate training identifiers; native qualification never rewrites training IDs')
        options=dict(request['training']);labels=options.pop('labels')
        strings(train.obs[labels],'training labels')
        model,bad=capture('training',lambda:celltypist.train(train.copy(),labels=labels,**options))
        model.write(str(out/'trained-model.pkl'));modelpath=out/'trained-model.pkl'
        if bad:raise ArithmeticError('Original fit emitted convergence/numerical warnings; model and partial outputs retained, no complete result')
    else:
        modelpath=root/'inputs/model.pkl'
    # Original Model.load checks get_all_models even for an absolute local path.
    # Populate its real private cache with the exact actual model, never a sentinel,
    # so the unchanged original loader does not download an unrelated model catalog.
    cache=Path(celltypist.models.models_path)/'omicsmatic-local-model.pkl'
    if cache.exists():raise ValueError('NEW analysis must have an empty owned model cache')
    shutil.copyfile(str(modelpath),str(cache))
    if pin(cache)!=pin(modelpath):raise ValueError('Actual local model cache copy changed')
    put(out/'local-model-cache.json',dict(actual_model_identity=pin(modelpath),cached_identity=pin(cache),original_Model_load_unmodified=True,placeholder_or_model_substitution=False))
    model=Model.load(str(modelpath))
    modelroot=root/'native-model';modelroot.mkdir()
    arrays={n:binary(modelroot/(n+'.f64'),v) for n,v in [('coefficients',model.classifier.coef_),('intercepts',model.classifier.intercept_),('means',model.scaler.mean_),('scales',model.scaler.scale_),('variances',model.scaler.var_)]}
    put(modelroot/'metadata.json',dict(edition=request['edition'],genes=strings(model.classifier.features,'model genes'),classes=strings(model.classifier.classes_,'model classes'),with_mean=bool(model.scaler.with_mean),arrays=arrays,classifier_type=type(model.classifier).__name__,classifier_parameters=model.classifier.get_params(),iterations=np.asarray(model.classifier.n_iter_).tolist(),scaler_samples=np.asarray(model.scaler.n_samples_seen_).tolist(),description=model.description))
    query=ad.read_h5ad(root/'inputs/query.h5ad');finite_matrix(query.X,'query expression')
    # Export the original loader's entire actual X/raw view before celltype mutates it.
    view,bad=capture('source-loader',lambda:Classifier(filename=query.copy(),model=Model.load(str(modelpath))))
    if bad:raise ArithmeticError('Original loader numerical warning')
    finite_matrix(view.indata,'original loader expression');cells=strings(view.indata_names,'query cells');genes=strings(view.indata_genes,'query genes')
    if len(cells)!=len(set(cells)) or len(genes)!=len(set(genes)):raise ValueError('Original native query view has duplicate identifiers; no rename or repair')
    projected_genes=strings(view.adata.var_names,'source AnnData genes');original_genes=strings(query.var_names,'original query genes')
    put(out/'input-view.json',dict(original_shape=list(query.shape),native_shape=list(view.indata.shape),original_cells=strings(query.obs_names,'original query cells'),original_X_genes=original_genes,source_AnnData_genes=projected_genes,native_genes=genes,source_selected_raw=view.indata is not view.adata.X,source_identifier_projection=original_genes!=projected_genes,no_external_identifier_or_expression_repair=True))
    if int(view.indata.shape[0])*int(view.indata.shape[1])*8>request['maximum_array_bytes']:raise MemoryError('Complete query export exceeds array capacity; no prefix')
    qroot=root/'native-query';qroot.mkdir();dense=view.indata.toarray() if hasattr(view.indata,'toarray') else np.asarray(view.indata)
    put(qroot/'metadata.json',dict(cells=cells,genes=genes,source_dtype=str(dense.dtype),array=binary(qroot/'expression.f64',dense)))
    options=dict(request['annotation']);reference=options.pop('reference_column');cluster=options.pop('over_clustering_column')
    if cluster:
        if cluster not in query.obs:raise ValueError('Supplied over-clustering metadata column is missing; never interpret it as a filename')
        strings(query.obs[cluster],'over-clustering labels');options['over_clustering']=cluster
    predictions,bad=capture('annotation',lambda:celltypist.annotate(query.copy(),model=str(modelpath),**options))
    predictions.to_table(str(out))
    if bad:raise ArithmeticError('Original annotation numerical warning')
    if predictions.predicted_labels.index.tolist()!=cells:raise ValueError('Whole original source cell order differs')
    if options['majority_voting'] and 'majority_voting' not in predictions.predicted_labels:raise ArithmeticError('Requested majority voting was skipped by original CellTypist (including <=50 cells); no complete requested result')
    expected=root/'original-predictions';expected.mkdir()
    metadata=dict(cells=cells,classes=strings(predictions.decision_matrix.columns,'probability classes'),labels=strings(predictions.predicted_labels.predicted_labels.astype(object),'predicted labels'),margins=binary(expected/'margins.f64',predictions.decision_matrix.values),probabilities=binary(expected/'probabilities.f64',predictions.probability_matrix.values))
    if options['majority_voting']:
        metadata.update(clusters=predictions.predicted_labels.over_clustering.astype(str).tolist(),majority_labels=strings(predictions.predicted_labels.majority_voting.astype(object),'majority labels'))
        fast_options={k:v for k,v in options.items() if k not in ['over_clustering','min_prop']};fast_options['majority_voting']=False
        fast,bad=capture('fast-crosscheck',lambda:celltypist.annotate(query.copy(),model=str(modelpath),**fast_options))
        fast.to_table(str(out),prefix='fast-')
        if bad or not np.array_equal(predictions.decision_matrix.values,fast.decision_matrix.values) or not np.array_equal(predictions.probability_matrix.values,fast.probability_matrix.values) or metadata['labels']!=fast.predicted_labels.predicted_labels.tolist():raise ArithmeticError('Ordinary and fast raw classification differ')
    if reference:
        if reference not in predictions.adata.obs:raise ValueError('Dotplot reference metadata missing')
        refer=predictions.adata.obs[reference];strings(refer,'dotplot references')
        field='majority_voting' if options['majority_voting'] else 'predicted_labels';assigned=predictions.predicted_labels[field]
        references=refer.cat.categories.tolist() if isinstance(refer.dtype,pd.CategoricalDtype) else sorted(set(refer));references=[x for x in references if x in set(refer)]
        dp,bad=capture('dotplot',lambda:celltypist.dotplot(predictions,use_as_reference=reference,use_as_prediction=field,show=False,return_fig=True))
        if bad:raise ArithmeticError('Original dotplot numerical warning')
        dp.make_figure();dp.savefig(str(out/'label-transfer-dotplot.png'));dp.savefig(str(out/'label-transfer-dotplot.pdf'))
        dp.dot_color_df.to_csv(out/'dotplot-mean-probabilities.csv');dp.dot_size_df.to_csv(out/'dotplot-cell-fractions.csv')
        metadata['dotplot']=dict(assigned=strings(assigned.astype(object),'dotplot assigned labels'),references=strings(refer,'dotplot reference labels'),prediction_categories=strings(assigned.cat.categories,'prediction category order'),reference_categories=references,prediction_order=dp.dot_size_df.index.tolist(),reference_order=dp.dot_size_df.columns.tolist(),fractions=binary(expected/'dotplot-fractions.f64',dp.dot_size_df.values),means=binary(expected/'dotplot-means.f64',dp.dot_color_df.values))
    put(expected/'metadata.json',metadata)
    annotated,bad=capture('annotated-h5ad',lambda:predictions.to_adata(insert_prob=True,insert_decision=False))
    annotated.write_h5ad(out/'annotated-whole-query.h5ad');plt.close('all')
    if bad or annotated.shape!=query.shape or annotated.obs_names.tolist()!=query.obs_names.tolist():raise ValueError('Whole annotated query population differs')
    if hasattr(query.X,'tocsr'):
        if (annotated.X!=query.X).nnz:raise ValueError('Annotated source expression changed')
    elif not np.array_equal(annotated.X,query.X):raise ValueError('Annotated source expression changed')
    if {p.name:pin(p) for p in (root/'inputs').iterdir()}!=input_files:raise ValueError('Captured complete source input changed')
    put(out/'all-warnings.json',diagnostics)
    put(out/'COMPLETED.json',dict(status='PASS_COMPLETE_ORIGINAL_CELLTYPIST_CPU_WORKFLOW',edition=request['edition'],operation=request['operation'],cells=len(cells),query_genes=len(genes),model_genes=len(model.classifier.features),classes=len(model.classifier.classes_),majority_voting=options['majority_voting'],original_dotplot=bool(reference),native_comparison_pending=True,whole_goal_complete=False))

if __name__=='__main__':
    root=Path(sys.argv[1])
    try:run(root)
    except BaseException as e:
        put(root/'SOURCE-FAILURE.json',dict(status='FAIL2_NO_COMPLETE_CELLTYPIST_RESULT',cause=repr(e),required_action='Preserve complete inputs, original model, warnings and partial outputs. Inspect process logs; diagnose numerical, data, source or capacity failure before a NEW output. Do not subset, repair identifiers/NaN or patch original source to force admission.'))
        (root/'source-failure-stack.txt').write_text(traceback.format_exc());raise
