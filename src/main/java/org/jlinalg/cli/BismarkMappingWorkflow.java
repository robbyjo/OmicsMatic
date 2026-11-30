/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.FastaSequenceIndex;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import org.jlinalg.sequence.BismarkCytosines;
import org.jlinalg.sequence.FastaIndexes;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original mapping, sample deduplication, explicit replicate concatenation and extraction. */
final class BismarkMappingWorkflow {
    private BismarkMappingWorkflow() { }
    record Captured(Path original,Identity identity,Path copy) { }
    record Mapped(Path bam,BismarkBams.Inspection inspection) { }
    record Lane(Path first,Path second,BismarkFastqs.Stats counts) { }
    static void execute(Path originalRequest,Path root,Runnable cancellation)throws IOException {
        BismarkRuntime.requireLinux();BismarkRuntime.safe(root.toString());
        Path copiedRequest=root.resolve("request.json");Identity requestIdentity=identity(originalRequest,5000000,cancellation);Files.copy(originalRequest,copiedRequest);
        if(!requestIdentity.equals(identity(originalRequest,5000000,cancellation))||!requestIdentity.pin().equals(pin(copiedRequest,5000000,cancellation)))throw new IOException("Original mapping request changed during capture");
        var request=BismarkMappingRequest.parse(object(json(copiedRequest,5000000)));long started=System.nanoTime();
        Runnable check=()->{cancellation.run();if((System.nanoTime()-started)/1000000>=request.limits().cohortWallMillis())throw new java.util.concurrent.CancellationException("Whole Bismark cohort exceeded declared wall capacity; no prefix admitted");};
        BismarkRuntime.Bound runtime=BismarkRuntime.open(request,check);var engine=new Engine(root,request,runtime,check,started);
        Path producer;try{producer=Path.of(BismarkMappingWorkflow.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();}catch(java.net.URISyntaxException invalid){throw new IOException("Actual producing JAR identity unavailable",invalid);}
        if(!Files.isRegularFile(producer)||!producer.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Run the actual packaged project JAR for original Bismark cohort execution; retain it with actual study results");Pin producerPin=pin(producer,1000000000,check);
        engine.captured.add(new Captured(originalRequest,requestIdentity,copiedRequest));engine.copiedBytes=requestIdentity.pin().bytes();
        Files.createDirectory(root.resolve("home"));Path workspace=Files.createDirectory(root.resolve("workspace"));Files.createDirectory(root.resolve("processes"));Path inputs=Files.createDirectory(root.resolve("inputs"));Path genome=Files.createDirectory(workspace.resolve("genome"));
        engine.capture(runtime.binding(),inputs.resolve("runtime-binding.json"));engine.capture(runtime.binding().getParent().resolve("COMPLETED.json"),inputs.resolve("runtime-setup-COMPLETED.json"));
        Path fasta=engine.capture(request.reference(),genome.resolve("reference.fa"));Path fai=Path.of(fasta+".fai");FastaIndexes.build(fasta).write(fai);var dictionary=new SAMSequenceDictionary();
        for(var sequence:new FastaSequenceIndex(fai)){if(sequence.getSize()>request.limits().contigBases())throw new IOException("Complete reference contig exceeds declared capacity");dictionary.addSequence(new SAMSequenceRecord(sequence.getContig(),Math.toIntExact(sequence.getSize())));}
        engine.dictionary=dictionary;var allLanes=new ArrayList<List<Lane>>();int sampleIndex=0;
        for(var sample:request.samples()) {
            var lanes=new ArrayList<Lane>();int laneIndex=0;
            for(var lane:sample.lanes()) {
                check.run();String prefix=String.format(Locale.ROOT,"sample-%06d-lane-%06d-",sampleIndex+1,++laneIndex);
                Path first=engine.capture(lane.first(),inputs.resolve(prefix+"r1"+(BismarkFastqs.gzip(lane.first())?".fq.gz":".fq")));
                Path second=lane.second()==null?null:engine.capture(lane.second(),inputs.resolve(prefix+"r2"+(BismarkFastqs.gzip(lane.second())?".fq.gz":".fq")));
                lanes.add(new Lane(first,second,BismarkFastqs.inspect(first,second,request.limits().readsPerLane(),request.limits().fileBytes(),request.limits().recordCharacters(),check)));
            }
            allLanes.add(List.copyOf(lanes));sampleIndex++;
        }
        engine.verifyInputs();engine.probes();
        engine.run("genome-preparation",List.of(runtime.perl().toString(),runtime.bismark().resolve("bismark_genome_preparation").toString(),engine.engineFlag(),"--path_to_bowtie",runtime.aligner().toString(),genome.toString()),workspace);
        var sampleOutputs=new ArrayList<Mapped>();var sampleResults=new ArrayList<Object>();sampleIndex=0;
        for(var sample:request.samples()) {
            check.run();Path sampleRoot=Files.createDirectory(workspace.resolve(String.format(Locale.ROOT,"sample-%06d",sampleIndex+1)));var laneOutputs=new ArrayList<Mapped>();long totalReads=0;int laneIndex=0;
            for(var lane:allLanes.get(sampleIndex)) {
                Path laneRoot=Files.createDirectory(sampleRoot.resolve(String.format(Locale.ROOT,"lane-%06d",++laneIndex)));var argv=new ArrayList<>(List.of(runtime.perl().toString(),runtime.bismark().resolve("bismark").toString(),engine.engineFlag(),"--bam","--path_to_bowtie",runtime.aligner().toString(),"--samtools_path",runtime.samtools().toString(),"--output_dir",laneRoot.toString(),"--temp_dir",laneRoot.toString()));
                if(sample.layout()==BismarkMappingRequest.Layout.SINGLE_PBAT)argv.add("--pbat");argv.add(genome.toString());
                if(sample.layout().paired())argv.addAll(List.of("-1",lane.first.toString(),"-2",lane.second.toString()));else argv.add(lane.first.toString());
                engine.run("map-s"+(sampleIndex+1)+"-l"+laneIndex,argv,laneRoot);
                Path report=unique(laneRoot,"*report.txt");String text=utf8(bytes(report,5000000));Matcher count=Pattern.compile("(?m)^(?:Sequence pairs|Sequences) analysed in total:\\s*(\\d+)\\s*$").matcher(text);
                if(!count.find()||Long.parseLong(count.group(1))!=lane.counts.reads()||count.find())throw new IOException("Original mapping report does not establish the entire declared lane population");
                long maximum=Math.multiplyExact(lane.counts.reads(),sample.layout().paired()?2:1);Path bam=unique(laneRoot,"*.bam");var inspected=BismarkBams.inspect(bam,dictionary,maximum,check);laneOutputs.add(new Mapped(bam,inspected));totalReads=Math.addExact(totalReads,lane.counts.reads());
            }
            long maximum=Math.multiplyExact(totalReads,sample.layout().paired()?2:1);Mapped combined=engine.concatenate(laneOutputs,sampleRoot.resolve("sample-original.bam"),sampleRoot,maximum);
            engine.run("deduplicate-s"+(sampleIndex+1),List.of(runtime.perl().toString(),runtime.bismark().resolve("deduplicate_bismark").toString(),sample.layout().paired()?"--paired":"--single","--bam","--samtools_path",runtime.samtools().toString(),combined.bam.toString()),sampleRoot);
            Path dedup=unique(sampleRoot,"*.deduplicated.bam");var inspected=BismarkBams.inspect(dedup,dictionary,maximum,check);if(inspected.records()>combined.inspection.records())throw new IOException("Original sample deduplication increased the complete alignment population");sampleOutputs.add(new Mapped(dedup,inspected));
            sampleResults.add(Map.of("sample_id",sample.id(),"cell_type",sample.cellType(),"layout",sample.layout(),"lanes",sample.lanes().size(),"original_reads_or_pairs",totalReads,"before_sample_deduplication",BismarkBams.summary(combined.inspection),"after_sample_deduplication",BismarkBams.summary(inspected),"bam",root.relativize(dedup).toString().replace('\\','/')));sampleIndex++;
        }
        var groupResults=new ArrayList<Object>();var warnings=new ArrayList<String>();int groupIndex=0;
        for(var group:request.groups()) {
            check.run();Path groupRoot=Files.createDirectory(workspace.resolve(String.format(Locale.ROOT,"group-%06d",++groupIndex)));var members=new ArrayList<Mapped>();long records=0;var sampleIds=new ArrayList<String>();
            for(int index:group.samples()){var mapped=sampleOutputs.get(index);members.add(mapped);records=Math.addExact(records,mapped.inspection.records());sampleIds.add(request.samples().get(index).id());}
            Mapped merged=engine.concatenate(members,groupRoot.resolve("group-deduplicated-samples.bam"),groupRoot,records);
            if(merged.inspection.records()!=records)throw new IOException("Group concatenation changed the complete already-deduplicated sample population");
            Path extract=Files.createDirectory(groupRoot.resolve("extracted"));var argv=new ArrayList<>(List.of(runtime.perl().toString(),runtime.bismark().resolve("bismark_methylation_extractor").toString(),group.paired()?"--paired-end":"--single-end","--samtools_path",runtime.samtools().toString(),"--bedGraph","--cytosine_report","--comprehensive","--gzip","--genome_folder",genome.toString(),"--output",extract.toString()));
            if(request.contexts().equals("ALL_CX"))argv.add("--CX_context");argv.add(merged.bam.toString());engine.run("extract-g"+groupIndex,argv,groupRoot);
            Path coverage=unique(extract,"*.bismark.cov.gz"),cytosines=unique(extract,request.contexts().equals("ALL_CX")?"*.CX_report.txt.gz":"*.CpG_report.txt.gz");
            var release=BismarkToolsCli.release(request.bismark());var contexts=BismarkCytosines.Contexts.valueOf(request.contexts());var limits=request.limits();
            var coveragePopulation=contexts==BismarkCytosines.Contexts.CG_ONLY?BismarkCytosines.CoveragePopulation.ORIGINAL_CPG_FILES:BismarkCytosines.CoveragePopulation.REFERENCE_CONTEXT;
            var sparse=BismarkCytosines.inspectCoverage(coverage,fasta,dictionary,BismarkCytosines.Coordinates.ONE_BASED,contexts,release,coveragePopulation,limits.reportRows(),limits.fileBytes(),limits.contigBases(),check);
            var complete=BismarkCytosines.inspectGenomeWide(cytosines,fasta,dictionary,BismarkCytosines.Coordinates.ONE_BASED,contexts,release,limits.reportRows(),limits.fileBytes(),limits.contigBases(),check);BismarkCytosines.reconcile(sparse,complete);
            var result=new LinkedHashMap<String,Object>();result.put("group_id",group.id());result.put("cell_type",group.cellType());result.put("sample_ids",sampleIds);result.put("header_policy","FIRST_HEADER_WITH_IDENTICAL_SQ_RG");result.put("already_sample_deduplicated_alignment_records",records);result.put("bam",root.relativize(merged.bam).toString().replace('\\','/'));result.put("coverage_file",root.relativize(coverage).toString().replace('\\','/'));result.put("genome_wide_file",root.relativize(cytosines).toString().replace('\\','/'));result.put("coverage",BismarkToolsCli.summary(sparse));result.put("genome_wide",BismarkToolsCli.summary(complete));groupResults.add(result);
            result.put("coverage_population",coveragePopulation);long nonCgUnassessed=contexts==BismarkCytosines.Contexts.CG_ONLY?Math.addExact(sparse.contexts().getOrDefault("CHG",0L),sparse.contexts().getOrDefault("CHH",0L)):0;
            result.put("non_cg_reference_coverage_rows_unassessed_by_cpg_genome_report",nonCgUnassessed);
            if(nonCgUnassessed>0)warnings.add("Group "+group.id()+": original CpG-file coverage contains "+nonCgUnassessed+" non-CG reference rows. Every raw call/count is retained and validated; these rows are outside the reference-CG genome report and remain unassessed by cross-report reconciliation. Inspect original calls before biological interpretation; no context/identifier repair is performed.");
            if(records==0||sparse.records()==0)warnings.add("Group "+group.id()+": zero mapped/covered observations are not biological absence.");
            if(sparse.boundaryRowsWithoutThreeBaseContext()>0||sparse.sourceExcludedBoundaryRows()>0)warnings.add("Group "+group.id()+": original source-excluded boundary calls remain in coverage and are unassessed by cross-report reconciliation.");
        }
        runtime.verify(check);engine.verifyInputs();check.run();if(!producerPin.equals(pin(producer,1000000000,check)))throw new IOException("Actual producing JAR changed during original cohort execution");
        warnings.add("Every concatenation uses the explicitly selected first header only after identical ordered SQ/RG checks. Every original contributing header is retained separately; its PG command lines are not rewritten or merged.");
        if(request.bismark().equals("0.20.0"))warnings.add("Original archive tag0.20.0 mapper reportsv0.19.1. Both identities are retained; the exact paper patch is unresolved.");
        warnings.add("No biological sample identity, preprocessing, lambda conversion, coverage filter or paper-specific cell/contact QC is inferred or imposed. This original WGBS/SE workflow is not the deposited YAP one/two-pass framework.");
        var sourcePins=new TreeMap<String,Object>();for(var captured:engine.captured)sourcePins.put(root.relativize(captured.copy).toString().replace('\\','/'),Map.of("original_path",captured.original.toString(),"bytes",captured.identity.pin().bytes(),"sha256",captured.identity.pin().sha256()));
        writeJson(root.resolve("INPUTS.json"),sourcePins);writeJson(root.resolve("SAMPLES.json"),sampleResults);writeJson(root.resolve("GROUPS.json"),groupResults);writeJson(root.resolve("PRODUCER.json"),Map.of("actual_jar",producer.toString(),"actual_jar_pin",producerPin));writeJson(root.resolve("RUNTIME.json"),Map.of("binding",runtime.binding().toString(),"binding_pin",runtime.bindingPin(),"binding_declaration",runtime.declaration(),"original_bismark_tag",request.bismark(),"aligner_profile",request.aligner(),"samtools",runtime.samtools().toString(),"qualification_scope","Original package/version probes and complete native source-output checks; no execution-history attestation"));
        Files.writeString(root.resolve("WARNINGS.md"),"ORIGINAL BISMARK EXECUTION AND NATIVE COMPLETE-COHORT CHECKS\n\n"+BismarkToolsCli.MAPPING_ACTION+"\n\n"+String.join("\n",warnings)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("COMPLETED.json"),Map.of("status","COMPLETE_ORIGINAL_BISMARK_SAMPLE_DEDUPLICATION_REPLICATE_EXTRACTION_COHORT","samples",sampleResults.size(),"groups",groupResults.size(),"deduplication","PER_SAMPLE_BEFORE_GROUPS","contexts",request.contexts(),"original_upstream_executed",true,"YAP_one_two_pass_qualified",false,"biological_QC_or_whole_paper_reproduced",false,"whole_goal_complete",false));
    }
    private static Path unique(Path directory,String glob)throws IOException {
        try(var stream=Files.newDirectoryStream(directory,glob)){var files=new ArrayList<Path>();for(Path file:stream)files.add(file);if(files.size()!=1||!Files.isRegularFile(files.get(0),LinkOption.NOFOLLOW_LINKS))throw new IOException("Require exactly one complete original output "+glob+"; inspect every original source log/output");return files.get(0);}
    }
    private static final class Engine {
        final Path root;final BismarkMappingRequest.Request request;final BismarkRuntime.Bound runtime;final Runnable check;final long started;final List<Captured> captured=new ArrayList<>();long copiedBytes;int serial;SAMSequenceDictionary dictionary;
        Engine(Path root,BismarkMappingRequest.Request request,BismarkRuntime.Bound runtime,Runnable check,long started){this.root=root;this.request=request;this.runtime=runtime;this.check=check;this.started=started;}
        String engineFlag(){return request.aligner().startsWith("bowtie2-")?"--bowtie2":"--bowtie1";}
        Path capture(Path source,Path target)throws IOException {
            check.run();long maximum=Math.min(request.limits().fileBytes(),request.limits().inputBytes()-copiedBytes);Identity before=identity(source,maximum,check);NextflowProcess.checkCapacity(root,request.limits().process(),before.pin().bytes(),1);
            long count=0;try(var input=Files.newInputStream(source);var output=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)) {byte[] buffer=new byte[65536];for(int n;(n=input.read(buffer))>=0;){check.run();count=Math.addExact(count,n);if(count>before.pin().bytes())throw new IOException("Original input grew during complete capture");output.write(buffer,0,n);}}
            if(count!=before.pin().bytes()||!before.equals(identity(source,maximum,check))||!before.pin().equals(pin(target,maximum,check)))throw new IOException("Original whole input changed during capture");copiedBytes=Math.addExact(copiedBytes,count);captured.add(new Captured(source,before,target));return target;
        }
        void verifyInputs()throws IOException {for(var file:captured){check.run();if(!file.identity.equals(identity(file.original,file.identity.pin().bytes(),check))||!file.identity.pin().equals(pin(file.copy,file.identity.pin().bytes(),check)))throw new IOException("Original/captured cohort input changed");}}
        NextflowProcess.Result run(String label,List<String> argv,Path cwd)throws IOException {
            check.run();long remaining=request.limits().cohortWallMillis()-(System.nanoTime()-started)/1000000;if(remaining<1)throw new IOException("Whole original Bismark cohort wall capacity exceeded");var p=request.limits().process();
            var limits=new NextflowProcess.Limits(Math.min(p.wallMillis(),remaining),p.addressSpaceBytes(),p.cpuSeconds(),p.fileBytes(),p.openFiles(),p.workspaceBytes(),p.fileCount(),p.processes(),p.threads(),p.sampledRssBytes(),p.monitorMillis());
            var result=NextflowProcess.executeSessionEnvironment(argv,runtime.environment(root),root.resolve("processes").resolve(String.format(Locale.ROOT,"%06d-%s",++serial,label)),cwd,root,limits,()->{if(!pin(runtime.binding(),1048576,check).equals(runtime.bindingPin()))throw new IOException("Runtime binding changed during cohort execution");},check);
            if(result.exitCode()!=0){if(label.startsWith("probe-"))throw new NextflowProcess.Unavailable("Original runtime version/load probe failed; skip analysis and inspect "+result.work());throw new IOException("Original Bismark/SAMtools stage failed: "+label+"; inspect "+result.work());}return result;
        }
        void probes()throws IOException {
            String expected=text(object(BismarkRuntime.profiles().get("bismark-"+request.bismark())).get("reported_mapper_version"));
            var bismark=run("probe-bismark",List.of(runtime.perl().toString(),runtime.bismark().resolve("bismark").toString(),"--version"),root.resolve("workspace"));
            if(!Pattern.compile("(?m)^\\s*Bismark Version:\\s*v?"+Pattern.quote(expected)+"\\s*$").matcher(utf8(bytes(bismark.stdout(),1048576))).find())throw new NextflowProcess.Unavailable("Exact original mapper banner/source-tag coupling unavailable; no version substitution");
            String executable=request.aligner().startsWith("bowtie2-")?"bowtie2":"bowtie",version=request.aligner().substring(request.aligner().lastIndexOf('-')+1);
            var aligner=run("probe-aligner",List.of(runtime.aligner().resolve(executable).toString(),"--version"),root.resolve("workspace"));if(!Pattern.compile("(?m)^[^\\r\\n]+ version "+Pattern.quote(version)+"\\s*$").matcher(utf8(bytes(aligner.stdout(),1048576))).find())throw new NextflowProcess.Unavailable("Exact original aligner version unavailable");
            var samtools=run("probe-samtools",List.of(runtime.samtools().toString(),"--version"),root.resolve("workspace"));String report=utf8(bytes(samtools.stdout(),1048576));if(!Pattern.compile("(?m)^samtools 1\\.9\\s*$").matcher(report).find()||!Pattern.compile("(?m)^Using htslib 1\\.9\\s*$").matcher(report).find())throw new NextflowProcess.Unavailable("Require exact original SAMtools1.9/HTSlib1.9 source build; no relabeling of the Strelka1.6 executable");
        }
        Mapped concatenate(List<Mapped> inputs,Path target,Path cwd,long maximum)throws IOException {
            BismarkBams.identicalConcatHeaders(inputs.stream().map(Mapped::inspection).toList());int header=0;for(var input:inputs)Files.writeString(cwd.resolve(String.format(Locale.ROOT,"original-contributing-header-%06d.sam",++header)),input.inspection.originalHeader(),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(inputs.size()==1)Files.copy(inputs.get(0).bam,target);else {
                var argv=new ArrayList<>(List.of(runtime.samtools().toString(),"cat","-h",cwd.resolve("original-contributing-header-000001.sam").toString(),"-o",target.toString()));for(var input:inputs)argv.add(input.bam.toString());run("concat",argv,cwd);
            }
            var result=BismarkBams.inspect(target,dictionary,maximum,check);long expected=0;for(var input:inputs)expected=Math.addExact(expected,input.inspection.records());if(result.records()!=expected)throw new IOException("Original SAMtools concatenation lost or added alignment records");return new Mapped(target,result);
        }
    }
}
