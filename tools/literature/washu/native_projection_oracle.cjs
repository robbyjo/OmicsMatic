// Compare against the pinned, unmodified WashU 54.0.4 AlignmentSegment methods.
// Usage: node native_projection_oracle.cjs FRONTEND SOURCE_BED POSITION OUTPUT_DIR
"use strict";
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
const [frontend,bed,position,out]=process.argv.slice(2);
const dependency=name=>require(require.resolve(name,{paths:[frontend]}));
const ts=dependency("typescript"),json5=dependency("json5");
require.extensions[".ts"]=(mod,source)=>{
  const compiled=ts.transpileModule(fs.readFileSync(source,"utf8"),{compilerOptions:{
    module:ts.ModuleKind.CommonJS,target:ts.ScriptTarget.ES2019,esModuleInterop:true}});
  mod._compile(compiled.outputText,source);
};
const model=name=>require(path.resolve(frontend,"src/model",name));
const {AlignmentRecord}=model("alignment/AlignmentRecord.ts");
const {AlignmentSegment}=model("alignment/AlignmentSegment.ts");
const ChromosomeInterval=model("interval/ChromosomeInterval.ts").default;
const query=ChromosomeInterval.parse(position);
function rows(name){
  const text=fs.readFileSync(path.resolve(out,name),"utf8").trimEnd().split(/\r?\n/);
  const columns=text.shift().split("\t");
  return text.map(l=>Object.fromEntries(l.split("\t").map((v,i)=>[columns[i],v])));
}
const projected=rows("alignments.tsv");
const fine=fs.existsSync(path.resolve(out,"fine.tsv"));
const sequences=fine ? rows("fine.tsv") : [];
let count=0,bases=0,negative=0;
for(const line of fs.readFileSync(bed,"utf8").split(/\r?\n/)){
  if(!line || line.startsWith("#") || line.startsWith("track "))continue;
  const [chr,start,end,payload]=line.split("\t");
  const locus=new ChromosomeInterval(chr,+start,+end);
  if(chr!==query.chr)continue;
  const visible=locus.getOverlap(query);
  if(!visible)continue;
  const item=json5.parse(payload.trim().startsWith("{") ? payload : "{"+payload+"}");
  const record=new AlignmentRecord({chr,start:+start,end:+end,3:item});
  const segment=new AlignmentSegment(record,visible.start-locus.start,visible.end-locus.start);
  const secondary=fine ? segment.getQueryLocusFine() : segment.getQueryLocus();
  const native=projected[count];
  assert.deepEqual([native.id,native.target_chrom,+native.target_start,+native.target_end,
    native.query_chrom,+native.query_start,+native.query_end,native.query_strand,native.mode],
    [String(record.name),chr,visible.start,visible.end,secondary.chr,secondary.start,secondary.end,record.queryStrand,fine?"fine":"rough"]);
  if(fine){
    const s=sequences[count];
    assert.equal(s.target_seq,segment.getTargetSequence());assert.equal(s.query_seq,segment.getQuerySequence());
    assert.equal(+s.column_start,segment.sequenceInterval.start);assert.equal(+s.column_end,segment.sequenceInterval.end);
    bases+=s.target_seq.length;
  }
  if(record.queryStrand==="-")negative++;
  count++;
}
assert.equal(count,projected.length);if(fine)assert.equal(count,sequences.length);
console.log(JSON.stringify({blocks:count,minus_blocks:negative,gapped_columns:fine?bases:null,source_mode:fine?"fine":"rough"}));
