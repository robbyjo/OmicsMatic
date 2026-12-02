# SPDX-License-Identifier: GPL-3.0-or-later
"""Require complete original controls; no successful prefix earns catalog credit."""
from pathlib import Path

PRODUCER=dict(bytes=245765615,sha256='e69258ad76f7914b88ca8921037ca97ebd396016d35bf86c945b8e5f770b72e6')
PROFILES={
    'pbmc-counts':dict(production='pbmc-produce-v2',replay='pbmc-replay-v2',input_profile='counts-dgC-original-constructor',
        cells=31021,genes=33694,reference='pbmc',reference_cells=36433,reference_features=5000,levels={'celltype.l1':8,'celltype.l2':30,'celltype.l3':57},renamed=0,
        stored_counts=27557749,score_cells=2946995,other_numeric_entries=58310661),
    'liver-counts':dict(production='liver-produce-v2',replay='liver-replay-v2',input_profile='counts-dgC-original-constructor',
        cells=272867,genes=32738,reference='liver',reference_cells=79492,reference_features=3000,levels={'celltype.l1':9,'celltype.l2':23},renamed=21,
        stored_counts=351710660,score_cells=8731744,other_numeric_entries=731526621),
    'pbmc-trusted':dict(production='pbmc-trusted-produce-v2',replay='pbmc-trusted-replay-v2',input_profile='trusted-Seurat-RDS',
        cells=31021,genes=33694,reference='pbmc',reference_cells=36433,reference_features=5000,levels={'celltype.l1':8,'celltype.l2':30,'celltype.l3':57},renamed=0,
        stored_counts=27557749,score_cells=2946995,other_numeric_entries=58310661)}
ASSETS=['map.R','workflow.py','bind_runtime.py','prepare_runtime.R','resume_runtime.R','prepare_queries.R','marker_snapshot.py','REFERENCES.json','README.md']
CLASSES=['org/jlinalg/cli/'+n+'.class'for n in ['AzimuthToolsCli','AzimuthMatrixAudit','AzimuthMarkersCli']]
CLASSES+=['org/jlinalg/singlecell/'+n+'.class'for n in ['ReferenceLabelScores','ReferenceMarkerPanel','ReferenceMarkerPanel$Marker','ReferenceMarkerPanel$Membership']]
RUNTIME_PROFILE='original-Azimuth051-Seurat601-native-R462-GSL28-v1'
HOMOLOGY='2e537225346dd1d6bf94139127371fb5362a0ffcf7e33e620283bcc794361f42'


def require(value,message):
    if not value:raise ValueError(message)


def original_exports(completed):
    prefix='session/original/'
    omitted={'SESSION.txt','ORIGINAL-WARNINGS.txt','original-query.rds'}
    return {name[len(prefix):]:value for name,value in completed['files'].items()
            if name.startswith(prefix) and name[len(prefix):] not in omitted}


def controls(cases):
    require(set(cases)==set(PROFILES),'All three complete input/reference profiles required')
    total=dict(original_jobs=0,fresh_replay_pairs=0,query_cell_instances=0,score_cells_checked=0,
               label_maximum_checks=0,other_numeric_entries_scanned=0,constructor_feature_rename_instances=0)
    for name,spec in PROFILES.items():
        case=cases[name];require(set(case)=={'production','replay','comparison'},'Complete original pair and comparison required: '+name)
        for phase in ['production','replay']:
            run=case[phase];label=spec[phase]
            require(run['run_name']==label and run['terminal']['exit']==0,'Actual terminal original job required: '+label)
            require(run['producing_jar']==PRODUCER,'Identical actual producing JAR required: '+label)
            complete,original,audit,inp,matrices,constructor,request=[run[k]for k in ['completion','original','native_audit','input','matrices','constructor','request']]
            require(complete['status']=='COMPLETE_SCOPED_ORIGINAL_AZIMUTH051_RNA_AND_NATIVE_EXPORT_AUDIT'
                    and complete['whole_goal_complete'] is False and complete['native_audit']==audit,'Complete outer/native admission required: '+label)
            require(original['status']=='COMPLETE_ORIGINAL_AZIMUTH051_RNA_MAPPING_EXPORT_ONLY'
                    and original['R']=='4.6.2' and original['Azimuth']=='0.5.1' and original['Seurat']=='6.0.1','Exact original provider export required')
            require(original['input_cells']==original['output_cells']==inp['cells']==audit['query_cells']==spec['cells'], 'Every original query cell required')
            require(original['input_features']==original['output_features']==inp['features']==spec['genes'],'Complete control gene populations required')
            require(inp['reference_cells']==audit['reference_cells']==spec['reference_cells'] and inp['reference_features']==spec['reference_features'], 'Entire released reference required')
            require(original['annotation_levels']==inp['annotation_levels']==audit['annotation_levels']==list(spec['levels']), 'Every source annotation level required')
            require(original['reductions']==['integrated_dr','ref.umap'],'Every original returned reduction required')
            require(original['random_seed']==request['random_seed']==20261202 and request['input_profile']==spec['input_profile']
                    and request['allow_reference_network'] is True,'Explicit original input/network/seed profile required')
            for flag in ['original_source_or_namespace_modified','native_anchor_or_SCT_fit','native_anchor_to_reference_binding_available','author_recipe_reproduced','whole_goal_complete','do_adt']:
                require(original[flag] is False,'Unsupported original scope claim: '+flag)
            require(original['original_RNA_defaults'] is True and inp['all_query_cells_selected'] is True
                    and inp['all_reference_cells_selected'] is True and inp['author_filtering_applied'] is False
                    and inp['manual_identifier_repair_applied'] is False,'Complete original default populations and explicit source operations required')
            require(constructor['input_profile']==audit['input_profile']==spec['input_profile']
                    and constructor['complete_numeric_slots_identical'] is True and constructor['manual_identifier_repair_applied'] is False
                    and constructor['source_feature_names_changed']==inp['original_constructor_feature_names_changed']==audit['original_constructor_feature_names_changed']==spec['renamed'],
                    'Full original constructor invariants required')
            if spec['input_profile']=='counts-dgC-original-constructor':
                require(constructor['SeuratObject']=='5.4.0' and constructor['function_name']=='Seurat::CreateSeuratObject'
                        and constructor['min_cells']==constructor['min_features']==0,'Original complete constructor, without filtering, required')
            require(audit['status']=='PASS_COMPLETE_AZIMUTH_EXPORTED_POPULATIONS_SCORES_AND_PROJECTIONS'
                    and audit['score_cells_checked']==spec['score_cells'] and audit['other_numeric_entries_scanned']==spec['other_numeric_entries']
                    and audit['label_maximum_checks']==spec['cells']*len(spec['levels']) and audit['zero_weight_queries']==0
                    and audit['unassigned_label_mass_query_levels']==0,'Every complete native scalar/label/mass check required')
            require(audit['native_recomputes_anchor_weights_SCT_UMAP_or_homology'] is False
                    and audit['native_anchor_to_reference_binding_available'] is False and audit['whole_goal_complete'] is False,'Native audit must not claim independent fitting or unavailable anchor binding')
            wanted={'input-counts','output-counts','anchor-weights','reduction-integrated_dr','reduction-ref.umap'}|{'scores-'+level for level in spec['levels']}
            require(set(matrices)==wanted,'No matrix or returned reduction may be omitted')
            for key in ['input-counts','output-counts']:
                m=matrices[key];require(m['kind']=='canonical-csc-i32le-f64le' and m['rows']==spec['genes']
                    and m['columns']==spec['cells'] and m['nonzeros']==spec['stored_counts'],'All supplied/returned control count entries required')
            weights=matrices['anchor-weights'];require(weights['columns']==spec['cells'] and weights['nonzeros']==50*spec['cells'],'Complete original default anchor-weight columns required')
            for level,classes in spec['levels'].items():
                m=matrices['scores-'+level]
                require(m['kind']=='dense-column-major-f64le' and m['rows']==classes and m['columns']==spec['cells']
                        and inp['levels'][level]==dict(classes=classes,missing_reference_labels=0),'All original model classes/score entries required; never truncate to portal class populations')
                order=run['class_orders'][level]
                require(len(order['original_classes'])==len(order['score_assay_features'])==classes
                        and [v.replace('_','-').replace('|','-')for v in order['original_classes']]==order['score_assay_features'],
                        'Keep original class labels and original source-sanitized assay feature names separately')
            for reduction,columns in [('integrated_dr',50),('ref.umap',2)]:
                m=matrices['reduction-'+reduction];require(m['rows']==spec['cells'] and m['columns']==columns,'Every original projected dimension/cell required')
            for m in matrices.values():
                if m['kind'].startswith('dense'):
                    require(all(m[k]==0 for k in ['NA_count','NaN_count','positive_infinity_count','negative_infinity_count']),'Unexpected original nonfinite model value cannot be admitted')
            files=complete['files']
            for member in ['p.i32le','i.i32le','x.f64le','rows.txt','columns.txt']:
                require(files['session/original/input-counts/'+member]==files['session/original/output-counts/'+member],
                        'Whole original control RNA counts/axes must remain unchanged after mapping')
            for position in ['before','after']:
                h=run['homology_'+position]
                require(h['sha256']==HOMOLOGY==run['captured_inputs']['homologs.rds']['sha256'] and h['bytes']==3458249
                    and h['locked_pre_post_read_only'] is True and h['original_wire_bytes_authenticated'] is False,
                    'Locked original homology bracketing and honest wire-read scope required')
            require(run['runtime_binding']['profile']==RUNTIME_PROFILE and run['runtime_binding']['pin']==dict(bytes=12038454,sha256='4ec736ecf823c7826ca07fbebd74b3c5054fb16c83e06dcd85411702674e8998'),
                    'Every original job must use the same complete unchanged provider binding')
            require(set(run['captured_bridge'])==set(ASSETS) and set(run['compiled_classes'])==set(CLASSES),'Complete actual source/class closure required')
            total['original_jobs']+=1;total['query_cell_instances']+=spec['cells'];total['score_cells_checked']+=audit['score_cells_checked']
            total['label_maximum_checks']+=audit['label_maximum_checks'];total['other_numeric_entries_scanned']+=audit['other_numeric_entries_scanned']
            total['constructor_feature_rename_instances']+=spec['renamed']
        comparison=case['comparison']
        require(comparison==dict(status='PASS_COMPLETE_ORIGINAL_NUMERIC_AXES_LABELS_REPLAY',all_exported_numeric_entries_compared=True,
            source_RDS_timestamps_and_serialized_runtime_pointers_compared=False,original_warnings_retained_separately=True),
            'Actual fresh original full-query replay required')
        require(original_exports(case['production']['completion'])==original_exports(case['replay']['completion']),
                'Every original numeric/axis/label/constructor export must match; no successful prefix')
        total['fresh_replay_pairs']+=1
    require(total==dict(original_jobs=6,fresh_replay_pairs=3,query_cell_instances=669818,score_cells_checked=29251468,
        label_maximum_checks=1463720,other_numeric_entries_scanned=1696295886,constructor_feature_rename_instances=42),'Whole control arithmetic differs')
    return total


def qualification(q):
    require(q['status']=='QUALIFIED_SCOPED_ORIGINAL_AZIMUTH051_RNA_AND_LOCKED_MARKER_ROLES','Complete original qualification required')
    require(q['qualification_is_not_execution_authentication'] is True,'Saved integrity qualification must not claim execution authentication')
    require(q['producing_jar']==PRODUCER and q['totals']==controls(q['complete_controls']),'All complete original controls required')
    require(set(q['actual_compiled_classes'])==set(CLASSES) and set(q['actual_embedded_bridge'])==set(ASSETS),'Actual complete producing class/resource closure required')
    for case in q['complete_controls'].values():
        for phase in ['production','replay']:
            run=case[phase]
            require(run['compiled_classes']==q['actual_compiled_classes'] and run['captured_bridge']==q['actual_embedded_bridge'],
                    'Every original command must use the identical actual producing class/source closure')
    receipts=q['reference_GCS']
    require(set(receipts)=={'references','bioconductor','markers'} and sum(len(r['files'])for r in receipts.values())==15,
            'Every selected reusable reference object required')
    for receipt in receipts.values():
        require(receipt['status']=='PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK'
            and receipt['existing_objects_overwritten_or_deleted'] is False and receipt['credentials_exported'] is False,'Exact create-only reference evidence required')
        require(all(r['full_generation_readback_verified'] is True and r['uri'].startswith('gs://fhs-data/joehanes/omicsmatic/')
            and str(r['generation']).isdigit()for r in receipt['files'].values()),'Complete approved exact-generation readback required')
    for name,spec in PROFILES.items():
        pair=q['complete_controls'][name]
        for phase in ['production','replay']:
            captured=pair[phase]['captured_inputs']
            for filename in ['ref.Rds','idx.annoy']:
                expected=receipts['references']['files'][spec['reference']+'/'+filename]
                require(all(captured['reference/'+filename][key]==expected[key]for key in ['bytes','sha256']), 'Entire released reference bytes required')
        for filename in ['query.rds','reference/ref.Rds','reference/idx.annoy','homologs.rds']:
            require(all(pair['production']['captured_inputs'][filename][key]==pair['replay']['captured_inputs'][filename][key]for key in ['bytes','sha256']),
                    'Fresh original replay must use every complete captured input unchanged')
    for member in ['p.i32le','i.i32le','x.f64le','rows.txt','columns.txt']:
        key='session/original/input-counts/'+member
        require(q['complete_controls']['pbmc-counts']['production']['completion']['files'][key]
            ==q['complete_controls']['pbmc-trusted']['production']['completion']['files'][key],
            'Both complete PBMC input types must export identical RNA counts and axes')
    for flag in ['source_or_namespace_patched','local_WSL_created_or_enabled','runtime_payload_exported','native_refits_anchors_SCT_homology_or_UMAP',
                 'historical_author_versions_or_references_inferred','author_recipe_reproduced','biological_accuracy_validated','whole_upstream_package_qualified','whole_goal_complete']:
        require(q[flag] is False,'Unsupported qualification scope: '+flag)
    require(q['new_family_credit']==q['new_primary_review_credit']==0,'Scientific control collection itself earns no catalog credit')
    require(q['junit']==dict(tests=5,failures=0,errors=0,skipped=0),'All five selected native JUnit tests required')
    require(q['operator_reference']==dict(weighted_cases=132,score_cells=4576,which_max_cases=12,Matrix_versions=['1.7.5','1.7.6'],
        complete_numeric_fixtures_identical=True,whole_Seurat_TransferData_function_executed=False),'Independent complete source operator reference and its limits required')
    require(len(q['portable_verifications'])==3 and {x['profile']for x in q['portable_verifications']}==set(PROFILES),'One actual Windows full-bundle verification per complete profile required')
    for result in q['portable_verifications']:
        require(result['exit']==0 and result['producing_jar']==PRODUCER and result['source_reexecuted'] is False
            and result['source_completion']==q['complete_controls'][result['profile']]['production']['completion_pin'],'Actual producing-JAR portable source binding required')
    for platform in ['Windows','Linux']:
        result=q['packaged_marker_contracts'][platform]
        require(result['producing_jar']==PRODUCER and len(result['commands'])==15 and result['complete_marker_rows_checked']==1246
                and result['all_five_levels_compared'] is True and result['empty_query_rows_checked']==566,'All complete current native marker/source contracts required')
        require(all(c['exit']==c['expected_exit']for c in result['commands']),'Actual packaged source/skip/failure exits required')
    contracts=q['native_matrix_contracts']
    require(contracts['status']=='PASS_COMPLETE_NATIVE_TABLE_BASELINE_AND_SIX_LAST_POPULATION_CORRUPTION_CONTRACTS'
        and len(contracts['contracts'])==7 and contracts['producing_jar']==PRODUCER
        and [x['actual_exit']for x in contracts['contracts']]==[0,2,2,2,2,2,2]
        and contracts['original_bundle_mutated'] is False and contracts['every_mutated_diagnostic_file_restored'] is True
        and contracts['original_full_CLI_verification_after_diagnostic_mutations']==0,'Complete baseline and every final-population corruption refusal required')
    prerequisite=q['prerequisite_contracts']
    require(prerequisite['status']=='PASS_ACTUAL_ORIGINAL_PREREQUISITE_CAPACITY_AND_PRESERVATION_CONTRACTS'
        and prerequisite['producing_jar']==PRODUCER and prerequisite['new_original_mapping_processes_started']==0
        and prerequisite['original_bundle_completion_unchanged'] is True
        and [c['exit']for c in prerequisite['commands']]==[3,3,3,2,2,0]
        and all(c['exit']==c['expected_exit']for c in prerequisite['commands']),
        'Actual forbidden network, missing provider, unsupported profile, whole-file capacity and preservation contracts required')
    require(q['marker_panel']['marker_rows']==1246 and q['marker_panel']['classes']==125 and q['marker_panel']['annotation_levels']==5
        and q['marker_panel']['short_original_PBMC_L3_lists']=={'B memory kappa':9,'B naive kappa':9,'CD8 TEM_1':8},'Whole variable-length portal lists required')
    require([(g['reference'],g['annotation_level'],g['classes'],g['marker_rows'],g['unique_genes'])for g in q['marker_panel']['groups']]
        ==[('human_pbmc','celltype.l1',7,70,60),('human_pbmc','celltype.l2',30,300,215),
           ('human_pbmc','celltype.l3',57,566,289),('human_liver','celltype.l1',8,80,79),('human_liver','celltype.l2',23,230,203)],
        'Complete portal populations must remain distinct from released mapping-model classes')
    require(q['source_review']['counts']==dict(papers=250,paragraph_contexts=8,positive_software_use_papers=3,
        positive_method_result_paragraphs=6,background_paragraphs=1,angular_paragraphs=1,remaining_text_contexts=2,attribute_contexts=1),
        'All250 original XMLs and named/nonsoftware/background roles required')
    return q['totals']
