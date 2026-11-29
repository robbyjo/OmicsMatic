"""Portable check of the unchanged BWA-MEM2 admission and exact dispatch inverse.

The original Windows transformer is retained byte-for-byte. Gzip header/deflate
encoding can differ by Python/zlib host; decoded before bytes, all source hashes,
line coordinates and exact literal dispatcher insertions must remain identical.
No scientific source, data, producer or expected-result identity is refreshed.
"""
import argparse,contextlib,json
from pathlib import Path
import bwa_mem2_catalog as prior
from catalog_source_integrity import reverse_delta

ROOT=prior.ROOT;SUPPLEMENT=prior.FOLDER+'/CATALOG-PORTABILITY.json'
CODE=['tools/literature/bwa_mem2_current_catalog.py','tools/literature/test_bwa_mem2_current_catalog.py']

def portable_descriptor(root,expected,actual):
 # Only compressed representation may vary. Every surrounding byte relationship
 # and every exact uncompressed before byte remains independently constrained.
 want=json.loads(json.dumps(expected));have=json.loads(json.dumps(actual))
 for document in(want,have):
  prior.require(len(document['paths'])==1,'Exact one dispatcher path required')
  for edit in document['paths'][0]['edits']:edit.pop('before_gzip_base64')
 prior.require(have==want,'Saved inverse differs beyond gzip representation')
 before=(root/prior.OLD_CLI).read_bytes();after=(root/prior.CLI).read_bytes()
 prior.require(reverse_delta(after,actual['paths'][0])==before,'Saved inverse decoded bytes differ')
 prior.dispatch_bytes(before,after);return actual

@contextlib.contextmanager
def metadata_encoding_context():
 original=prior.compatibility
 def portable(root):return portable_descriptor(root,original(root),prior.read(root/prior.COMPAT))
 prior.compatibility=portable
 try:yield
 finally:prior.compatibility=original

def check(root):
 root=Path(root).resolve();record=prior.read(root/SUPPLEMENT)
 prior.require(record['status']=='PASS_EXACT_DISPATCH_INVERSE_GZIP_REPRESENTATION_PORTABILITY_ONLY'and record['scientific_identities_or_original_sources_refreshed']is False and record['failed_Linux_catalog_attempt_retained']is True,'Portability scope differs')
 prior.require(record['sources']=={name:prior.pin(root/name)for name in CODE},'Portable checker/test source changed')
 prior.require(all(prior.pin(root/name)==value for name,value in record['unchanged_original_admission'].items()),'Original frozen admission/source/metadata changed')
 with metadata_encoding_context():return prior.check(root)

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args()
 try:print(json.dumps(check(args.root),indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete portable BWA-MEM2 catalog verification. Retain original sources, metadata, producers and failed attempts; resolve the exact cause without refreshing identities: '+str(failure))
