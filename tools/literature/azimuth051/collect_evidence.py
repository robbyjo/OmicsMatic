# SPDX-License-Identifier: GPL-3.0-or-later
"""Read complete owned scientific-control metadata only; never execute/install tools."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
if __package__:
    from .qualification import ASSETS,CLASSES,PRODUCER,PROFILES,require
else:
    from qualification import ASSETS,CLASSES,PRODUCER,PROFILES,require


def pin(path):
    with path.open('rb') as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def read(path):return json.loads(path.read_bytes())


def archive(jar):
    require(pin(jar)==PRODUCER,'Exact actual producing JAR required')
    def value(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    with zipfile.ZipFile(jar) as source:
        return ({name:value(source.read(name))for name in CLASSES},
                {name:value(source.read('org/jlinalg/omics/azimuth051/'+name))for name in ASSETS})


def collect(runtime,runner):
    jar=runner/'omicsmatic-azimuth051-v2.jar';compiled,embedded=archive(jar)
    cases={}
    for profile,spec in PROFILES.items():
        case={}
        for phase in ['production','replay']:
            name=spec[phase];root=runner/'runs'/name
            terminal=read(runner/(name+'-TERMINAL.json'))
            require(terminal['exit']==0 and (root/'COMPLETED.json').is_file() and not (root/'FAILURE.json').exists(),
                    'Actual complete terminal original job required: '+name)
            complete=read(root/'COMPLETED.json');classes,source=archive(root/'producer.jar')
            original=root/'session/original'
            declarations=read(original/'ORIGINAL-COMPLETED.json')
            binding_path=root/'session/runtime-binding.json';binding=read(binding_path)
            case[phase]=dict(run_name=name,terminal=terminal,producing_jar=pin(root/'producer.jar'),
                completion_pin=pin(root/'COMPLETED.json'),completion=complete,
                original=declarations,native_audit=read(root/'NATIVE-AUDIT.json'),input=read(original/'INPUT.json'),
                matrices=read(original/'MATRICES.json'),constructor=read(original/'CONSTRUCTOR.json'),
                request=read(root/'session/effective-request.json'),captured_inputs=read(root/'session/CAPTURED-INPUTS.json'),
                homology_before=read(original/'HOMOLOGY-BEFORE.json'),homology_after=read(original/'HOMOLOGY-AFTER.json'),
                class_orders={level:dict(original_classes=(original/'levels'/level/'classes.txt').read_text(encoding='utf8').splitlines(),
                    score_assay_features=(original/('scores-'+level)/'rows.txt').read_text(encoding='utf8').splitlines())for level in declarations['annotation_levels']},
                runtime_binding=dict(profile=binding['profile'],pin=pin(binding_path)),
                compiled_classes=classes,captured_bridge={name:pin(root/'source'/name)for name in ASSETS},
                original_command=read(root/'session/COMMAND.json'),original_process=read(root/'session/PROCESS.json'),
                original_warnings=(original/'ORIGINAL-WARNINGS.txt').read_text(encoding='utf8'),
                original_stderr_pin=pin(root/'session/original.stderr'))
            require(case[phase]['captured_bridge']==embedded==source and classes==compiled,'Every actual source/class closure must match')
        case['comparison']=read(runner/'runs'/spec['replay']/'REPLAY.json');cases[profile]=case
    return dict(status='COMPLETE_ACTUAL_ORIGINAL_AZIMUTH_CONTROL_METADATA_ONLY',complete_controls=cases,
        producing_jar=PRODUCER,actual_compiled_classes=compiled,actual_embedded_bridge=embedded,
        reference_GCS={name:read(runtime/'metadata'/filename)for name,filename in [
            ('references','REFERENCE-GCS.json'),('bioconductor','BIOC-REFERENCE-GCS.json'),('markers','MARKER-REFERENCE-GCS.json')]},
        original_runtime_setup=read(runtime/'metadata/ORIGINAL-RUNTIME-LOAD.json'),
        original_GitHub_source_locks=read(runtime/'metadata/GITHUB-SOURCE-LOCKS.json'),original_GSL_source_lock=read(runtime/'metadata/GSL-SOURCE-LOCK.json'),
        prerequisite_contracts=read(runner/'prerequisite-contracts-v2/CONTRACTS.json'),
        Linux_packaged_marker_contracts=read(runner/'packaged-contracts-v2/CONTRACTS.json'),
        marker_panel=read(runtime/'references/markers-extracted-v1/PANEL.json'),
        private_Matrix176_operator=dict(reference=read(runtime/'operator-reference-v3/REFERENCE.json'),
            generator=pin(runner/'source-v2/reference_scores.R'),
            fixtures={name:pin(runtime/'operator-reference-v3'/name)for name in ['weighted-cases.tsv','which-max.tsv']}),
        source_code_or_runtime_payload_exported=False,metadata_capture_executed_scientific_analysis=False,
        qualification_still_required=True,new_family_credit=0,whole_goal_complete=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['runtime','runner','out']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    require(not args.out.exists(),'NEW evidence file required')
    result=collect(args.runtime.resolve(strict=True),args.runner.resolve(strict=True))
    with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],profiles=len(result['complete_controls']),new_family_credit=0)))
