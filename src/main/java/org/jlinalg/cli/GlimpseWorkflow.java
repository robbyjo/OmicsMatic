/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicLong;
import static org.jlinalg.cli.NextflowFiles.*;

/** Captures and preflights the whole declared cohort before any original imputation stage. */
final class GlimpseWorkflow {
    private GlimpseWorkflow() { }
    record Captured(Path original,Identity identity,Path copy) { }
    static List<String> execute(Path originalRequest,Path root,Runnable cancellation)throws IOException {
        Identity requestIdentity=identity(originalRequest,5000000,cancellation);Path copy=root.resolve("request.json");Files.copy(originalRequest,copy);
        if(!requestIdentity.equals(identity(originalRequest,5000000,cancellation))||!requestIdentity.pin().equals(pin(copy,5000000,cancellation)))throw new IOException("Original complete GLIMPSE request changed during capture");
        var request=GlimpseRequest.parse(NextflowParameters.parse(utf8(bytes(copy,5000000)),5000000,1000000));
        GlimpseRuntime.requireHost();var runtime=GlimpseRuntime.open(request.runtime(),request.edition(),cancellation);
        if(root.startsWith(runtime.root())||runtime.root().startsWith(root))throw new IOException("New GLIMPSE analysis output and private runtime must be separate");
        Path producer;
        try { producer=Path.of(GlimpseWorkflow.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath(); }
        catch(java.net.URISyntaxException invalid) { throw new IOException("Actual producing JAR identity unavailable",invalid); }
        if(!Files.isRegularFile(producer)||!producer.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Execute the actual packaged OmicsMatic JAR for complete GLIMPSE cohort analysis");
        var engine=new Engine(root,request,runtime,producer,pin(producer,1000000000,cancellation),cancellation);
        engine.captured.add(new Captured(originalRequest,requestIdentity,copy));engine.inputBytes=requestIdentity.pin().bytes();
        Path inputs=Files.createDirectory(root.resolve("inputs")),workspace=Files.createDirectory(root.resolve("workspace"));
        engine.capture(request.runtime(),inputs.resolve("runtime-binding.json"));engine.capture(runtime.root().resolve("COMPLETED.json"),inputs.resolve("runtime-setup-COMPLETED.json"));
        var prepared=new ArrayList<GlimpseStages.Prepared>();var inputReports=new ArrayList<Object>();int number=0;
        for(var task:request.tasks()) {
            engine.check.run();String name=String.format(Locale.ROOT,"task-%06d",++number);Path in=Files.createDirectory(inputs.resolve(name)),out=Files.createDirectory(workspace.resolve(name));
            var reference=engine.variants(task.reference(),in,"reference");Path map=null,fasta=null,initialization=null;GlimpseReference.Reference local=null;
            var details=new LinkedHashMap<String,Object>();details.put("task_id",task.id());details.put("contig",task.contig());details.put("genome_build_declared",task.genomeBuild());
            details.put("genome_build_independently_inferred",false);details.put("reference_allele_policy",task.allelePolicy().name());
            if(task.map()!=null) {
                byte[] signature;try(var stream=Files.newInputStream(task.map())) { signature=stream.readNBytes(2); }
                boolean gzip=signature.length==2&&(signature[0]&255)==31&&(signature[1]&255)==139;
                map=engine.capture(task.map(),in.resolve(gzip?"genetic-map.gmap.gz":"genetic-map.gmap"));details.put("genetic_map_rows",GlimpseReference.map(map,request.limits(),engine.check));
            } else engine.warn(task.id()+": explicit SOURCE_CONSTANT_RATE requests the original map-free behavior. Genome assembly and recombination-map provenance are not inferred.");
            if(task.fasta()!=null) {
                var f=task.fasta();String base=f.format().equals("FASTA_BGZF")?"reference.fa.gz":"reference.fa";
                fasta=engine.capture(f.file(),in.resolve(base));Path fai=engine.capture(f.fai(),Path.of(fasta+".fai"));Path gzi=f.gzi()==null?null:engine.capture(f.gzi(),Path.of(fasta+".gzi"));
                local=GlimpseReference.fasta(new GlimpseRequest.Fasta(fasta,fai,f.format(),gzi),out.resolve("native-reference.fa"),request.limits(),engine.check);
                if(local.decodedCopy()) { engine.freeze(local.plain());engine.freeze(Path.of(local.plain()+".fai")); }
                Path mismatches=out.resolve("reference-REF-mismatches.tsv");var alleles=GlimpseReference.alleles(reference,task,local,mismatches,request.limits(),engine.check);engine.freeze(mismatches);
                details.put("reference_REF_rows_checked",alleles.checked());details.put("reference_REF_mismatches",alleles.mismatches());
                if(alleles.mismatches()>0)engine.warn(task.id()+": REPORT_AND_PRESERVE retains "+alleles.mismatches()+" original REF/FASTA disagreements unchanged. Inspect "+root.relativize(mismatches)+"; no allele/build repair is performed.");
            } else engine.warn(task.id()+": FASTA absent by explicit declaration; REF/assembly consistency is UNASSESSED. No contig renaming, liftover or reference download is applied.");
            var ref=GlimpseVariantPreflight.inspect(task,request.edition(),reference,GlimpseVariantPreflight.Role.REFERENCE,out.resolve("reference-markers.bin"),request.limits(),engine.check);
            engine.freeze(ref.markers().path());engine.cells(ref.input());details.put("reference",summary(ref));
            if(ref.missingReferenceAlleles()>0)engine.warn(task.id()+": original reference reader interprets "+ref.missingReferenceAlleles()+" missing alleles as reference alleles. Original GT remains unchanged; inspect the reference before scientific interpretation.");
            if(ref.unphasedReferenceCells()>0)engine.warn(task.id()+": "+ref.unphasedReferenceCells()+" observed diploid reference GT cells are unphased. Original GLIMPSE uses their supplied allele order without testing phase; no phase is fabricated.");
            Path likelihoods=null;GlimpseVariantPreflight.Inspection gl=null;var alignments=new ArrayList<Path>();var alignmentReports=new ArrayList<Object>();
            if(task.target().kind()==GlimpseRequest.TargetKind.LIKELIHOODS) {
                var input=engine.variants(task.target().likelihoods(),in,"likelihoods");likelihoods=input.file();
                gl=GlimpseVariantPreflight.inspect(task,request.edition(),input,GlimpseVariantPreflight.Role.LIKELIHOODS,out.resolve("likelihood-markers.bin"),request.limits(),engine.check);
                engine.freeze(gl.markers().path());engine.cells(gl.input());details.put("likelihoods",summary(gl));
                if(gl.missingLikelihoodCells()>0)engine.warn(task.id()+": "+gl.missingLikelihoodCells()+" selected original likelihood cells are missing or their PL/GL field is absent. The original reader retains its initial likelihoods for unavailable fields; original records remain unchanged, without inserted vectors or invented GT. Imputation without observed likelihoods is not biological evidence of absence.");
                if(gl.nonfiniteLikelihoodValues()>0)engine.warn(task.id()+": "+gl.nonfiniteLikelihoodValues()+" original GL values are nonfinite. They remain unchanged for source execution; nonfinite scientific outputs cannot be admitted.");
            } else {
                int sample=0;
                for(var a:task.target().alignments()) {
                    String basename=String.format(Locale.ROOT,"alignment-%06d.%s",++sample,a.format().toLowerCase(Locale.ROOT));Path file=engine.capture(a.file(),in.resolve(basename));
                    Path index=engine.capture(a.index(),Path.of(file+"."+a.indexFormat().toLowerCase(Locale.ROOT)));
                    var report=GlimpseAlignments.inspect(new GlimpseRequest.Alignment(file,index,a.format(),a.indexFormat(),a.sample()),local,task.contig(),request.limits(),engine.check);
                    engine.alignmentRecords=Math.addExact(engine.alignmentRecords,report.records());if(engine.alignmentRecords>request.limits().alignmentRecords())throw new IOException("Whole declared alignment cohort exceeds record capacity; no task prefix analyzed");
                    alignments.add(file);alignmentReports.add(alignmentSummary(a.sample().id(),report));
                    if(report.mappedByContig().getOrDefault(task.contig(),0L)==0)engine.warn(task.id()+": alignment "+sample+" has no mapped records on the declared contig; source imputation may rely entirely on the reference. This is not biological absence.");
                    if(report.recordsWithoutRg()>0||report.recordsWithoutSm()>0||!report.reportedSamples().equals(Set.of(a.sample().id())))
                        engine.warn(task.id()+": alignment "+sample+" RG/SM evidence is missing or differs from the explicit GLIMPSE sample ID. The supplied original --ind-name/BAM-list mapping is retained; donor identity is not independently established.");
                    if(report.unmappedNonstandardAnnotations()>0)engine.warn(task.id()+": "+report.unmappedNonstandardAnnotations()+" original unmapped records have nonstandard mapping annotations. Original GLIMPSE ignores mapping annotations on unmapped reads; all original fields remain unchanged.");
                }
                details.put("alignments",alignmentReports);
            }
            var overlap=new HashSet<>(ref.header().samples());overlap.retainAll(task.target().samples().stream().map(GlimpseRequest.Sample::id).toList());
            if(!overlap.isEmpty())engine.warn(task.id()+": "+overlap.size()+" target labels also occur in the reference. Original exclude-matching-reference-samples is "+task.settings().excludeMatchingReference()+"; verify reference independence without hiding shared donors by renaming.");
            Path ploidy=out.resolve("literal-sample-ploidies.txt");var ploidies=new StringBuilder();for(var s:task.target().samples())ploidies.append(s.id()).append('\t').append(s.ploidy()).append('\n');engine.write(ploidy,ploidies.toString());
            if(task.settings().initializationFile()!=null) {
                initialization=engine.capture(task.settings().initializationFile(),in.resolve("original-initialization.txt"));engine.expertText(initialization,task,ref.header().samples().size());
            }
            var expected=GlimpseExpectedMarkers.build(ref.markers(),gl==null?null:gl.markers(),task.settings().imputeReferenceOnly(),out.resolve("expected-markers.bin"),request.limits(),engine.check);engine.freeze(expected.expected().path());
            details.put("expected_output_markers",expected.expected().records());details.put("reference_only_marker_occurrences",gl==null?null:expected.referenceOnlyRows());details.put("target_only_marker_occurrences",gl==null?null:expected.targetOnlyRows());
            if(gl!=null&&expected.referenceOnlyRows()>0)engine.warn(task.id()+": "+expected.referenceOnlyRows()+" reference marker occurrences lack exact target REF/ALT matches. The explicit source reference-only setting is retained; no allele flip/normalization is attempted.");
            prepared.add(new GlimpseStages.Prepared(task,new GlimpseCommands.Inputs(reference.file(),likelihoods,alignments,map,fasta,ploidy,initialization),ref,expected,out));inputReports.add(details);
        }
        engine.verify();var outputs=new ArrayList<Object>();int originalCommands=0;
        for(var task:prepared) {
            var result=GlimpseStages.execute(task,runtime,root,request.limits(),engine::verify,engine.check);originalCommands+=result.stages().size();
            for(String warning:result.warnings())engine.warn(task.task().id()+": "+warning);
            var stages=new ArrayList<Object>();for(var stage:result.stages())stages.add(Map.of("name",stage.name(),"command",stage.command(),"process_record",root.relativize(stage.process().work()).toString(),"exit_code",stage.process().exitCode(),"owned_live_after_cleanup",stage.process().ownedLiveAfterCleanup()));
            outputs.add(Map.of("task_id",task.task().id(),"final_bcf",root.relativize(result.finalBcf()).toString(),"records",result.output().records(),"genotype_cells",result.output().genotypeCells(),"phased_diploid_cells",result.output().phasedDiploidCells(),"original_commands",stages,"complete",result.output().complete()));
            engine.freezeTree(task.directory());
        }
        engine.verify();writeJson(root.resolve("INPUTS.json"),inputReports);writeJson(root.resolve("RESULTS.json"),outputs);
        Files.writeString(root.resolve("WARNINGS.md"),"COMPLETE DECLARED GLIMPSE COHORT - WARNINGS REQUIRE REVIEW\n\n"+String.join("\n",engine.warnings)+"\n\n"+GlimpseToolsCli.ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.TRUNCATE_EXISTING);
        var complete=new LinkedHashMap<String,Object>();complete.put("status","COMPLETE_ORIGINAL_GLIMPSE_DECLARED_COHORT");complete.put("edition",request.edition());complete.put("tasks",outputs.size());complete.put("original_analysis_commands",originalCommands);
        complete.put("producing_jar",Map.of("path",producer.toString(),"bytes",engine.producerPin.bytes(),"sha256",engine.producerPin.sha256()));complete.put("warnings",engine.warnings);
        complete.put("all_declared_inputs_retained",true);complete.put("original_input_captures",engine.manifest());complete.put("files",manifest(tree(root,request.limits().process().fileCount(),request.limits().process().workspaceBytes(),request.limits().fileBytes(),engine.check)));
        complete.put("biological_accuracy_proven",false);complete.put("author_recipe_reproduced",false);complete.put("execution_history_authenticated",false);
        String encoded=NextflowJson.json(complete)+"\n";NextflowProcess.checkCapacity(root,request.limits().process(),encoded.getBytes(StandardCharsets.UTF_8).length,1);engine.verify();Files.writeString(root.resolve("COMPLETED.json"),encoded,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        return List.copyOf(engine.warnings);
    }
    private static Map<String,Object> summary(GlimpseVariantPreflight.Inspection value) {
        return Map.ofEntries(Map.entry("records",value.input().records()),Map.entry("samples",value.header().samples()),Map.entry("selected_contig_rows",value.selectedRows()),Map.entry("biallelic_rows",value.biallelicRows()),
                Map.entry("source_eligible_rows",value.sourceEligibleRows()),Map.entry("source_skipped_monomorphic_rows",value.skippedMonomorphic()),Map.entry("original",value.input().original()),Map.entry("original_index",value.input().originalIndex()));
    }
    private static Map<String,Object> alignmentSummary(String id,GlimpseAlignments.Report value) {
        return Map.ofEntries(Map.entry("declared_sample",id),Map.entry("format",value.format()),Map.entry("records",value.records()),Map.entry("mapped",value.mapped()),Map.entry("unmapped",value.unmapped()),Map.entry("reported_samples",List.copyOf(new TreeSet<>(value.reportedSamples()))),
                Map.entry("records_without_RG",value.recordsWithoutRg()),Map.entry("records_without_SM",value.recordsWithoutSm()),Map.entry("unmapped_records_with_nonstandard_mapping_annotations",value.unmappedNonstandardAnnotations()),Map.entry("complete_indexed_mapped_contig_populations_verified",value.complete()),Map.entry("verified_reference_M5",value.verifiedM5()),Map.entry("used_reference_contigs_without_M5",List.copyOf(new TreeSet<>(value.usedContigsWithoutM5()))));
    }
    private static final class Engine {
        final Path root,producer;final GlimpseRequest.Request request;final GlimpseRuntime.Bound runtime;final Pin producerPin;final Runnable check;
        final List<Captured> captured=new ArrayList<>();final Map<Path,Pin> fixed=new LinkedHashMap<>();final List<String> warnings=new ArrayList<>();long inputBytes,genotypeCells,alignmentRecords;
        Engine(Path root,GlimpseRequest.Request request,GlimpseRuntime.Bound runtime,Path producer,Pin producerPin,Runnable cancel) {
            this.root=root;this.request=request;this.runtime=runtime;this.producer=producer;this.producerPin=producerPin;long started=System.nanoTime();var last=new AtomicLong();
            check=()-> {
                cancel.run();long now=System.nanoTime();if((now-started)/1000000>=request.limits().wallMillis())throw new java.util.concurrent.CancellationException("Whole declared GLIMPSE cohort wall capacity exceeded; no task prefix admitted");
                long previous=last.get();if(now-previous>250000000&&last.compareAndSet(previous,now))try { NextflowProcess.checkCapacity(root,request.limits().process(),0,0); }catch(IOException capacity) { throw new UncheckedIOException(capacity); }
            };
        }
        void warn(String message)throws IOException { if(warnings.size()>=request.limits().reportRows())throw new IOException("Complete cohort warnings exceed report_rows; increase capacity without suppressing warnings");warnings.add(message); }
        void cells(GlimpseVariants.Report report)throws IOException { genotypeCells=Math.addExact(genotypeCells,Math.multiplyExact(report.records(),report.samples()));if(genotypeCells>request.limits().genotypeCells())throw new IOException("Complete input cohort sample-cell capacity exceeded; no source analysis started"); }
        Path capture(Path source,Path destination)throws IOException {
            check.run();if(source.startsWith(root))throw new IOException("Original GLIMPSE inputs must remain outside NEW owned output");long remaining=Math.min(request.limits().fileBytes(),request.limits().inputBytes()-inputBytes);
            if(remaining<0)throw new IOException("Whole GLIMPSE input byte capacity exceeded");Identity original=identity(source,remaining,check);NextflowProcess.checkCapacity(root,request.limits().process(),original.pin().bytes(),1);
            try(var in=Files.newInputStream(source);var out=Files.newOutputStream(destination,StandardOpenOption.CREATE_NEW)) {
                byte[] buffer=new byte[65536];long count=0;for(int n;(n=in.read(buffer))>=0;) { check.run();if((count+=n)>original.pin().bytes())throw new IOException("Original GLIMPSE input grew while captured");out.write(buffer,0,n); }
                if(count!=original.pin().bytes())throw new IOException("Original GLIMPSE input shrank while captured");
            }
            if(!original.equals(identity(source,remaining,check))||!original.pin().equals(pin(destination,remaining,check)))throw new IOException("Complete original/captured GLIMPSE input identity differs");
            captured.add(new Captured(source,original,destination));inputBytes=Math.addExact(inputBytes,original.pin().bytes());return destination;
        }
        GlimpseRequest.Variants variants(GlimpseRequest.Variants source,Path directory,String stem)throws IOException {
            Path file=capture(source.file(),directory.resolve(stem+(source.format().equals("BCF2_2")?".bcf":".vcf.gz"))),index=capture(source.index(),Path.of(file+"."+source.indexFormat().toLowerCase(Locale.ROOT)));
            return new GlimpseRequest.Variants(file,index,source.format(),source.indexFormat());
        }
        void freeze(Path file)throws IOException {
            Pin current=pin(file,request.limits().fileBytes(),check),previous=fixed.putIfAbsent(file,current);
            if(previous!=null&&!previous.equals(current))throw new IOException("Previously completed GLIMPSE file changed; its saved identity cannot be refreshed");
        }
        void freezeTree(Path directory)throws IOException {
            var files=tree(directory,request.limits().process().fileCount(),request.limits().process().workspaceBytes(),request.limits().fileBytes(),check);
            for(String name:files.keySet())freeze(directory.resolve(name));
        }
        void write(Path file,String text)throws IOException { byte[] raw=text.getBytes(StandardCharsets.UTF_8);NextflowProcess.checkCapacity(root,request.limits().process(),raw.length,1);if(raw.length>request.limits().fileBytes())throw new IOException("Complete cohort text file exceeds capacity");Files.write(file,raw,StandardOpenOption.CREATE_NEW);freeze(file); }
        void verify()throws IOException {
            check.run();runtime.verify(check);if(!pin(producer,1000000000,check).equals(producerPin))throw new IOException("Actual producing GLIMPSE JAR changed");
            for(var file:captured)if(!file.identity.equals(identity(file.original,file.identity.pin().bytes(),check))||!file.identity.pin().equals(pin(file.copy,file.identity.pin().bytes(),check)))throw new IOException("Original/captured complete GLIMPSE input changed");
            for(var file:fixed.entrySet())if(!file.getValue().equals(pin(file.getKey(),request.limits().fileBytes(),check)))throw new IOException("Completed native GLIMPSE preflight/stage file changed");
        }
        List<Object> manifest() { var rows=new ArrayList<Object>();for(var file:captured)rows.add(Map.of("original",file.original.toString(),"copy",root.relativize(file.copy).toString(),"bytes",file.identity.pin().bytes(),"sha256",file.identity.pin().sha256()));return rows; }
        void expertText(Path path,GlimpseRequest.Task task,int referenceSamples)throws IOException {
            var l=request.limits();var text=new MinimacVcf.Limits(1,1,1,l.fileBytes(),Math.min(1000000000000L,l.decodedBytes()),Math.min(16777216,l.lineCharacters()),l.fileBytes(),1);long rows=0,expected=task.target().samples().stream().mapToLong(GlimpseRequest.Sample::ploidy).sum();
            try(var lines=new MinimacVcf.Lines(path,text)) { for(String line;(line=lines.next())!=null;) {
                check.run();if(request.edition().equals("1.1.1")) { if(!line.isEmpty()&&line.chars().anyMatch(Character::isWhitespace))throw new IOException("Original init-pool requires literal one-name lines"); }
                else {
                    rows++;if(rows>expected)throw new IOException("Original state-list has extra target haplotype rows");
                    if(!line.isBlank())for(String token:line.trim().split("\\s+"))try { long id=Long.parseLong(token);if(id<0||id>=2L*referenceSamples)throw new IOException("Original state-list haplotype index exceeds possible reference population"); }catch(NumberFormatException invalid) { throw new IOException("Invalid original state-list integer",invalid); }
                }
            }}
            if(request.edition().equals("2.0.1")&&rows!=expected)throw new IOException("Original state-list target haplotype population differs");
        }
    }
}
