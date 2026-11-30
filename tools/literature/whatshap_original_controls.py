#!/usr/bin/env python3
"""Complete original WhatsHap fixtures, before native execution-adapter qualification."""
import argparse,hashlib,json,os
from pathlib import Path
import shutil,subprocess,sys
import pysam

def require(ok,message):
 if not ok:raise ValueError(message)
def pin(path):
 value=hashlib.sha256()
 with path.open('rb')as stream:
  for data in iter(lambda:stream.read(1048576),b''):value.update(data)
 return dict(bytes=path.stat().st_size,sha256=value.hexdigest())
def write(path,value):path.write_bytes((json.dumps(value,indent=2)+'\n').encode())
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--binding',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--jar',type=Path);p.add_argument('--java',type=Path);p.add_argument('--probe-classes',type=Path);a=p.parse_args();require(all(x is None for x in[a.jar,a.java,a.probe_classes])or all(x is not None for x in[a.jar,a.java,a.probe_classes]),'Native comparison requires all three actual producing JAR/Java/driver paths');root=a.out.absolute();root.mkdir(mode=0o700);binding=json.loads(a.binding.read_bytes());source=Path(binding['source'])/'tests/data';python=Path(binding['python']);require(Path(sys.prefix)==python.parent.parent,'Use the exact separately prepared original runtime interpreter')
 inputs=root/'inputs';inputs.mkdir();processes=root/'processes';processes.mkdir();commands=[]
 def run(argv,expected=0):
  number=len(commands)+1;record=processes/('%03d'%number);record.mkdir();command=[str(x)for x in argv]
  environment=dict(PATH=str(python.parent)+':/usr/bin:/bin',HOME=str(root),TMPDIR=str(root),LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',REF_PATH=str(root/'no-remote-reference'),REF_CACHE=str(root/'no-reference-cache'))
  with(record/'stdout').open('xb')as stdout,(record/'stderr').open('xb')as stderr:result=subprocess.run(command,cwd=root,env=environment,stdout=stdout,stderr=stderr,timeout=300)
  value=dict(argv=command,exit_code=result.returncode,expected_exit_code=expected);write(record/'COMMAND.json',value);commands.append(value);require(result.returncode==expected,'Original source command failed: '+str(record))
  return record/'stdout'
 def copied(name):
  target=inputs/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source/name,target);return target
 producing_jar=None;runtime_checks=[]
 def native_runtime_check():
  output=run([a.java,'-Xmx512m','-cp',str(a.probe_classes)+os.pathsep+str(a.jar),'org.jlinalg.cli.WhatsHapVariantProbe','--runtime-binding',a.binding,binding['edition']]);result=json.loads(output.read_bytes());require(result['status']=='PASS_INDEPENDENT_COMPLETE_ORIGINAL_RUNTIME_PAYLOADS'and result['edition']==binding['edition']and result['interpreter_alias_retained'],'Independent original runtime admission differs');runtime_checks.append(result)
 if a.jar is not None:producing_jar=pin(a.jar);native_runtime_check()
 short=inputs/'short-genome';short.mkdir();fasta=copied('short-genome/short-ref.fasta');vcf=copied('short-genome/short.vcf');sam=copied('short-genome/short.sam');bam=short/'short.bam'
 original_vcf=copied('haplotag_2.vcf.gz');copied('haplotag_2.vcf.gz.tbi');original_bam=copied('haplotag.bam');copied('haplotag.bam.bai')
 positive_fasta=copied('random0.fasta');positive_vcf=copied('indels.vcf');positive_sam=copied('indels.sam');positive_bam=inputs/'indels.bam'
 pysam.faidx(str(fasta));pysam.view('-b','-o',str(bam),str(sam),catch_stdout=False);pysam.index(str(bam));pysam.faidx(str(positive_fasta));pysam.view('-b','-o',str(positive_bam),str(positive_sam),catch_stdout=False);pysam.index(str(positive_bam))
 original_pins={str(x.relative_to(root)):pin(x)for x in inputs.rglob('*')if x.is_file()};phased=root/'phased.vcf';read_list=root/'phased-reads.tsv'
 zero_stdout=run([python,'-I','-B','-m','whatshap','phase','--reference',fasta,'--output',phased,'--output-read-list',read_list,vcf,bam])
 def variants(path):
  with pysam.VariantFile(path)as file:return list(file.header.samples),[(r.contig,r.pos,r.ref,r.alts,r.id,{s:tuple(sorted((repr(x)for x in r.samples[s]['GT'])))for s in file.header.samples})for r in file]
 require(variants(vcf)==variants(phased),'Original trusted-genotype phase changed the complete literal variant/allele/sample population')
 with pysam.VariantFile(phased)as file:phased_calls=sum(call.phased and call.get('PS')is not None for row in file for call in row.samples.values())
 require(phased_calls==0,'Original RG-less default control changed its observed no-sample outcome')
 zero_case=dict(label='whole-original-short-genome-no-RG-default',phased_calls=phased_calls,source_warning="Sample 'sample' not found in any BAM/CRAM file.",no_identifier_or_flag_repair=True)
 require(zero_case['source_warning']in(zero_stdout.parent/'stderr').read_text(),'Missing original absent-sample diagnostic')
 phased=root/'phased-positive.vcf';read_list=root/'positive-phased-reads.tsv'
 run([python,'-I','-B','-m','whatshap','phase','--reference',positive_fasta,'--output',phased,'--output-read-list',read_list,positive_vcf,positive_bam])
 require(variants(positive_vcf)==variants(phased),'Original positive phase changed the complete variant/allele/sample population')
 with pysam.VariantFile(phased)as file:phased_calls=sum(call.phased and call.get('PS')is not None for row in file for call in row.samples.values())
 require(phased_calls>0,'Whole upstream indel phasing fixture produced no phased calls')
 compressed=root/'phased.vcf.gz';pysam.tabix_compress(str(phased),str(compressed),force=False);pysam.tabix_index(str(compressed),preset='vcf',force=False)
 tagged=root/'tagged-reference.bam';haplotags=root/'reference-haplotags.tsv';run([python,'-I','-B','-m','whatshap','haplotag','--reference',positive_fasta,'--output',tagged,'--output-haplotag-list',haplotags,compressed,positive_bam])
 output=root/'tagged-original-no-reference.bam';original_list=root/'original-haplotags.tsv'
 run([python,'-I','-B','-m','whatshap','haplotag','--no-reference','--output',output,'--output-haplotag-list',original_list,original_vcf,original_bam])
 def records(path):
  with pysam.AlignmentFile(path)as stream:return [x for x in stream.fetch(until_eof=True)]
 def core(record):
  return(record.query_name,record.flag,record.reference_id,record.reference_start,record.mapping_quality,record.cigarstring,record.next_reference_id,record.next_reference_start,record.template_length,record.query_sequence,tuple(record.query_qualities or[]),sorted((k,repr(v),t)for k,v,t in record.get_tags(with_value_type=True)if record.is_unmapped or k not in['HP','PS','PC']))
 populations=[]
 for before,after,label in[(positive_bam,tagged,'whole-original-indels-reference'),(original_bam,output,'whole-original-haplotag-no-reference')]:
  first,second=records(before),records(after);require(len(first)==len(second)and[core(x)for x in first]==[core(x)for x in second],'Original haplotag changed the whole input alignment population');assigned=sum(x.has_tag('HP')for x in second);require(assigned>0,'Original haplotag fixture has no assigned reads')
  if label=='whole-original-haplotag-no-reference':
   for row in second:
    if row.has_tag('HP'):require(int(row.query_name[-1])==row.get_tag('HP'),'Original truth-labelled haplotag differs')
  populations.append(dict(label=label,alignment_records=len(first),assigned_reads=assigned))
 native=[];native_bam=[]
 if a.jar is not None:
  for before,after,label in[(vcf,root/'phased.vcf','zero'),(positive_vcf,phased,'positive')]:
   output=run([a.java,'-Xmx512m','-cp',str(a.probe_classes)+os.pathsep+str(a.jar),'org.jlinalg.cli.WhatsHapVariantProbe',before,after]);result=json.loads(output.read_bytes());require(result['variants']==len(variants(before)[1])and result['phased_heterozygotes']==(0 if label=='zero'else phased_calls),'Whole native/original VCF population differs');native.append(dict(case=label,result=result))
  for before,after,expected in[(positive_bam,tagged,2),(original_bam,root/'tagged-original-no-reference.bam',20)]:
   output=run([a.java,'-Xmx512m','-cp',str(a.probe_classes)+os.pathsep+str(a.jar),'org.jlinalg.cli.WhatsHapVariantProbe','--alignments',before,Path(str(before)+'.bai'),after]);result=json.loads(output.read_bytes());require(result['records']==expected and result['primary_tagged']==expected and result['per_contig_mapped_index_populations_verified'],'Whole native/original BAM population differs');native_bam.append(result)
  native_runtime_check()
  require(pin(a.jar)==producing_jar,'Actual producing JAR changed')
 require(all(pin(root/name)==value for name,value in original_pins.items()),'Whole captured original inputs changed')
 write(root/'COMPLETED.json',dict(status='ORIGINAL_WHATSHAP_WHOLE_FIXTURES_EXECUTED',edition=binding['edition'],commands=len(commands),original_tool_commands=4,native_vcf_commands=len(native),native_bam_commands=len(native_bam),native_runtime_commands=len(runtime_checks),producing_jar=producing_jar,native_vcf_comparisons=native,native_bam_comparisons=native_bam,native_runtime_checks=runtime_checks,phased_calls=phased_calls,zero_case=zero_case,populations=populations,all_whole_input_records_retained=True,no_original_source_or_package_patches=True,external_input_subsets=False,biological_replication=False,native_adapter_qualified=False,catalog_credit=0));print(json.dumps(dict(edition=binding['edition'],phased_calls=phased_calls,zero_case=zero_case,populations=populations,native_vcf=native,native_bam=native_bam,native_runtime=runtime_checks)))
if __name__=='__main__':main()
