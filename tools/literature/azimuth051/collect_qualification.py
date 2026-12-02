# SPDX-License-Identifier: GPL-3.0-or-later
"""Qualify actual completed metadata and native controls; never create catalog credit."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile
if __package__:
    from .qualification import ASSETS,CLASSES,PRODUCER,PROFILES,controls,qualification,require
else:
    from qualification import ASSETS,CLASSES,PRODUCER,PROFILES,controls,qualification,require

ROOT=Path(__file__).resolve().parents[3]
FOLDER='docs/literature/azimuth051-runtime-validation'
RUNTIME_FILES=['tools/literature/azimuth051/'+name for name in ASSETS]+['src/main/resources/org/jlinalg/omics/azimuth051/'+name for name in ASSETS]
JAVA_FILES=['src/main/java/'+name.removesuffix('.class')+'.java' for name in CLASSES if '$'not in name]
REFERENCE_FILES=['src/test/resources/org/jlinalg/singlecell/reference-label-scores/'+name for name in ['REFERENCE.json','weighted-cases.tsv','which-max.tsv']]
CODE=RUNTIME_FILES+JAVA_FILES+REFERENCE_FILES+[
    'tools/literature/azimuth051/reference_scores.R','tools/literature/azimuth051/source_audit.py',
    'src/test/java/org/jlinalg/singlecell/ReferenceLabelScoresTest.java','src/test/java/org/jlinalg/singlecell/ReferenceMarkerPanelTest.java',
    'examples/ReferenceLabelScoresExample.java','docs/literature/azimuth051-source-audit/SOURCE-REVIEW.json']
REVIEWERS=['tools/literature/azimuth051/'+name for name in ['qualification.py','collect_evidence.py','collect_qualification.py',
    'check_packaged.py','check_matrix_contracts.py','AzimuthMatrixProbe.java','verify_portable.py','sync_resources.py']]


def pin(path):
    with path.open('rb') as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def read(path):return json.loads(path.read_bytes())


def collect(args):
    evidence=read(args.evidence);require(evidence['status']=='COMPLETE_ACTUAL_ORIGINAL_AZIMUTH_CONTROL_METADATA_ONLY','Complete actual original metadata required')
    require(evidence['source_code_or_runtime_payload_exported'] is False and evidence['metadata_capture_executed_scientific_analysis'] is False,'Metadata-only capture required')
    require(pin(args.jar)==PRODUCER,'Actual producing JAR required')
    totals=controls(evidence['complete_controls'])
    private=evidence['private_Matrix176_operator']
    require(private['reference']['Matrix']=='1.7.6' and private['reference']['R']=='4.6.2'
        and private['generator']==pin(ROOT/'tools/literature/azimuth051/reference_scores.R')
        and private['fixtures']=={name:pin(ROOT/'src/test/resources/org/jlinalg/singlecell/reference-label-scores'/name)for name in ['weighted-cases.tsv','which-max.tsv']},
        'Complete independent original Matrix1.7.6 operator fixtures must byte-match both committed numeric references')
    junit=dict(tests=0,failures=0,errors=0,skipped=0)
    for name in ['ReferenceLabelScoresTest','ReferenceMarkerPanelTest']:
        test=ET.parse(args.junit/('TEST-org.jlinalg.singlecell.'+name+'.xml')).getroot()
        for key in junit:junit[key]+=int(test.attrib[key])
    require(junit==dict(tests=5,failures=0,errors=0,skipped=0),'Actual five passing JUnit tests required')
    with zipfile.ZipFile(args.jar) as jar:
        for name in ASSETS:
            raw=jar.read('org/jlinalg/omics/azimuth051/'+name)
            require(raw==(ROOT/'tools/literature/azimuth051'/name).read_bytes()==(ROOT/'src/main/resources/org/jlinalg/omics/azimuth051'/name).read_bytes(),
                    'Ordinary producing/source mirrors differ: '+name)
        require(set(evidence['actual_compiled_classes'])==set(CLASSES),'Complete compiled closure required')
        for name in CLASSES:
            raw=jar.read(name);expected=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
            require(expected==evidence['actual_compiled_classes'][name] and pin(args.classes/name)==expected,'Actual original/local compiled class differs: '+name)
    portable=[read(args.portable/(name+'.json'))for name in PROFILES]
    result=dict(schema_version=1,status='QUALIFIED_SCOPED_ORIGINAL_AZIMUTH051_RNA_AND_LOCKED_MARKER_ROLES',
        recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        producing_jar=PRODUCER,actual_compiled_classes=evidence['actual_compiled_classes'],actual_embedded_bridge=evidence['actual_embedded_bridge'],
        complete_controls=evidence['complete_controls'],totals=totals,junit=junit,
        operator_reference=dict(weighted_cases=132,score_cells=4576,which_max_cases=12,Matrix_versions=['1.7.5','1.7.6'],
            complete_numeric_fixtures_identical=True,whole_Seurat_TransferData_function_executed=False),
        operator_reference_fixtures={name:pin(ROOT/name)for name in REFERENCE_FILES},
        private_Matrix176_reference=private,
        portable_verifications=portable,native_matrix_contracts=read(args.matrix_contracts),
        packaged_marker_contracts=dict(Windows=read(args.marker_contracts),Linux=evidence['Linux_packaged_marker_contracts']),
        prerequisite_contracts=evidence['prerequisite_contracts'],marker_panel=evidence['marker_panel'],reference_GCS=evidence['reference_GCS'],
        source_review=read(ROOT/'docs/literature/azimuth051-source-audit/SOURCE-REVIEW.json'),
        actual_runtime_setup=evidence['original_runtime_setup'],original_GitHub_source_locks=evidence['original_GitHub_source_locks'],
        original_GSL_source_lock=evidence['original_GSL_source_lock'],
        source_files={name:pin(ROOT/name)for name in CODE},qualification_reviewers={name:pin(ROOT/name)for name in REVIEWERS},
        evidence_identity=pin(args.evidence),qualification_is_not_execution_authentication=True,
        source_or_namespace_patched=False,local_WSL_created_or_enabled=False,runtime_payload_exported=False,
        native_refits_anchors_SCT_homology_or_UMAP=False,historical_author_versions_or_references_inferred=False,
        author_recipe_reproduced=False,biological_accuracy_validated=False,whole_upstream_package_qualified=False,
        new_family_credit=0,new_primary_review_credit=0,whole_goal_complete=False)
    qualification(result)
    require(not args.out.exists(),'NEW qualification required')
    with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['evidence','jar','junit','classes','portable','matrix-contracts','marker-contracts','out']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();value=collect(args)
    print(json.dumps(dict(status=value['status'],totals=value['totals'],new_family_credit=0)))
