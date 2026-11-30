/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Entire declared cohort is captured and checked before original analysis starts. */
final class WhatsHapWorkflow {
    private WhatsHapWorkflow() { }
    record Captured(Path original, Identity identity, Path copy) { }
    record Prepared(WhatsHapRequest.Task task, Path directory, Path variants, Path fasta,
            SAMSequenceDictionary reference, List<Path> alignments, List<WhatsHapAlignments.Inspection> inspections,
            WhatsHapVariants.Inspection variantInspection,WhatsHapVariants.ReferenceInspection referenceInspection) { }

    static List<String> execute(Path originalRequest, Path root, Runnable cancellation) throws IOException {
        Identity requestIdentity = identity(originalRequest, 5000000, cancellation);
        Path requestCopy = root.resolve("request.json"); Files.copy(originalRequest, requestCopy);
        if (!requestIdentity.equals(identity(originalRequest, 5000000, cancellation)) || !requestIdentity.pin().equals(pin(requestCopy, 5000000, cancellation)))
            throw new IOException("Original complete WhatsHap request changed during capture");
        Object metadata=json(requestCopy,5000000);WhatsHapRuntime.requireLinux();
        var request = WhatsHapRequest.parse(metadata); long started = System.nanoTime();
        Runnable check = () -> { cancellation.run(); if ((System.nanoTime() - started) / 1000000 >= request.limits().wallMillis())
            throw new java.util.concurrent.CancellationException("Whole WhatsHap cohort wall capacity exceeded; no completed task prefix admitted"); };
        var runtime = WhatsHapRuntime.open(request.runtime(), request.edition(), WhatsHapRuntime.Limits.defaults(), check);
        if (root.startsWith(runtime.root())) throw new IOException("Analysis output must be outside the separately prepared runtime");
        Path producer;
        try { producer = Path.of(WhatsHapWorkflow.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath(); }
        catch (java.net.URISyntaxException invalid) { throw new IOException("Actual producing JAR identity unavailable", invalid); }
        if (!Files.isRegularFile(producer) || !producer.toString().endsWith(".jar")) throw new NextflowProcess.Unavailable("Run the actual packaged OmicsMatic JAR for WhatsHap cohort execution");
        var engine = new Engine(root, request, runtime, check, started, producer, pin(producer, 1000000000, check));
        engine.captured.add(new Captured(originalRequest, requestIdentity, requestCopy)); engine.inputBytes = requestIdentity.pin().bytes();
        if (engine.inputBytes > request.limits().inputBytes()) throw new IOException("Complete request exceeds declared total input capacity");
        Files.createDirectory(root.resolve("home")); Files.createDirectory(root.resolve("processes"));
        Path inputs = Files.createDirectory(root.resolve("inputs")), workspace = Files.createDirectory(root.resolve("workspace"));
        Path helper = workspace.resolve("workflow_transport.py"); Files.write(helper, WhatsHapRuntime.asset("workflow_transport.py"), StandardOpenOption.CREATE_NEW); engine.freeze(helper);
        engine.capture(runtime.binding(), inputs.resolve("runtime-binding.json"));
        engine.capture(runtime.root().resolve("COMPLETED.json"), inputs.resolve("runtime-setup-COMPLETED.json"));
        var prepared = new ArrayList<Prepared>(); int taskNumber = 0;
        // No external analysis can run while any declared task is still uncaptured.
        for (var task : request.tasks()) {
            String name = String.format(Locale.ROOT, "task-%06d", ++taskNumber);
            Path in = Files.createDirectory(inputs.resolve(name)), out = Files.createDirectory(workspace.resolve(name));
            Path vcf = engine.capture(task.variants(), in.resolve("variants.vcf-input")), fasta = null; SAMSequenceDictionary dictionary = null;
            if (task.reference() != null) {
                fasta = engine.capture(task.reference().fasta(), in.resolve("reference.fa"));
                Path fai = engine.capture(task.reference().fai(), in.resolve("reference.fa.fai")); dictionary = Strelka2Inputs.reference(fasta, fai);
                if (dictionary.size() > request.limits().contigs() || dictionary.getSequences().stream().anyMatch(s -> s.getSequenceLength() > request.limits().contigBases()))
                    throw new IOException("Whole explicit reference exceeds declared contig capacity");
            } else engine.warnings.add(task.id() + ": explicit --no-reference reduces allele-detection quality; REF/reference identity remains unassessed.");
            Path mismatchReport=fasta==null?null:out.resolve("reference-mismatches.tsv");
            var refInspection=WhatsHapVariants.inspectReference(vcf,fasta,dictionary,request.limits().vcf(),request.referencePolicy()==WhatsHapRequest.ReferencePolicy.REQUIRE_MATCH,mismatchReport,request.limits().reportRows(),check);
            var variants = refInspection.variants();if(mismatchReport!=null)engine.freeze(mismatchReport);
            if(refInspection.mismatchRows()>0)engine.warnings.add(task.id()+": REPORT_AND_PRESERVE passes "+refInspection.mismatchRows()+" VCF REF/reference disagreements unchanged to original WhatsHap. All mismatches are listed in "+engine.relative(mismatchReport)+". Variant/reference consistency and biological phase accuracy are unassessed; no allele repair is applied.");
            if (variants.samples().size() != 1 && (task.phase() != null && task.phase().ignoreReadGroups() || task.tag() != null && task.tag().ignoreReadGroups()))
                throw new IOException("Explicit ignore-read-groups requires exactly one literal VCF sample; no identity inference");
            var alignments = new ArrayList<Path>(); var inspections = new ArrayList<WhatsHapAlignments.Inspection>(); int alignmentNumber = 0;
            for (var original : task.alignments()) {
                Path bam = engine.capture(original.file(), in.resolve(String.format(Locale.ROOT, "alignment-%06d.%s", ++alignmentNumber, original.format().toLowerCase(Locale.ROOT))));
                Path index = engine.capture(original.index(), Path.of(bam + "." + original.indexFormat().toLowerCase(Locale.ROOT)));
                var inspection = WhatsHapAlignments.inspect(bam, index, fasta, dictionary, request.limits().bam(), check);
                if (!inspection.format().startsWith(original.format())) throw new IOException("Declared original alignment transport differs from actual input");
                alignments.add(bam); inspections.add(inspection);
                if(inspection.unmappedRecordsWithNonstandardMappingFields()>0)
                    engine.warnings.add(task.id()+": alignment "+alignmentNumber+" retains "+inspection.unmappedRecordsWithNonstandardMappingFields()+" original unmapped records with nonstandard MAPQ/start/mate-start annotations. Original WhatsHap ignores these mapping annotations on unmapped reads and copies them unchanged; inspect the original producer if unexpected. No repair or filtering is applied.");
                if (inspection.recordsWithoutRG() > 0 || inspection.recordsWithoutSM() > 0)
                    engine.warnings.add(task.id() + ": alignment " + alignmentNumber + " has " + inspection.recordsWithoutRG() + " records without RG and " + inspection.recordsWithoutSM() + " without SM. Source matching/zero outcomes are retained.");
                if (inspection.reportedSamples().stream().noneMatch(variants.samples()::contains))
                    engine.warnings.add(task.id() + ": alignment " + alignmentNumber + " has no declared RG/SM sample in the VCF. Default phase may produce no phased calls; this does not establish biological absence.");
            }
            if (task.phase() != null && task.phase().ignoreReadGroups() || task.tag() != null && task.tag().ignoreReadGroups())
                engine.warnings.add(task.id() + ": ignore-read-groups is an explicit supplied assumption that reads belong to the single VCF sample; donor identity is not independently established.");
            prepared.add(new Prepared(task, out, vcf, fasta, dictionary, List.copyOf(alignments), List.copyOf(inspections), variants,refInspection));
        }
        engine.verify(); engine.probes(helper);
        var results = new ArrayList<Object>();
        for (var task : prepared) results.add(engine.executeTask(task, helper));
        engine.verify();
        writeJson(root.resolve("INPUTS.json"), engine.inputManifest()); writeJson(root.resolve("RESULTS.json"), results);
        Files.writeString(root.resolve("WARNINGS.md"), "WARNINGS - COMPLETE DECLARED WHATSHAP COHORT\n\nFindings: "+engine.warnings.size()+"\n\n"+String.join("\n",engine.warnings)+"\n\n"+WhatsHapToolsCli.ACTION+"\n", StandardCharsets.UTF_8, StandardOpenOption.TRUNCATE_EXISTING);
        var inventory = tree(root, request.limits().process().fileCount(), request.limits().process().workspaceBytes(), request.limits().fileBytes(), check);
        var completed = new LinkedHashMap<String, Object>(); completed.put("status", "COMPLETE_ORIGINAL_WHATSHAP_DECLARED_COHORT");
        completed.put("edition", request.edition()); completed.put("operation", request.operation()); completed.put("tasks", results.size());
        completed.put("reference_allele_policy",request.referencePolicy());
        completed.put("original_analysis_commands", engine.analysisCommands); completed.put("all_declared_inputs_retained", true);
        completed.put("producing_jar", Map.of("path", producer.toString(), "bytes", engine.producerPin.bytes(), "sha256", engine.producerPin.sha256()));
        completed.put("warnings", engine.warnings); completed.put("files", manifest(inventory));
        completed.put("biological_phase_accuracy_proven", false); completed.put("execution_history_authenticated", false);
        String encoded = NextflowJson.json(completed) + "\n"; NextflowProcess.checkCapacity(root, request.limits().process(), encoded.getBytes(StandardCharsets.UTF_8).length, 1);
        engine.verify(); Files.writeString(root.resolve("COMPLETED.json"), encoded, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        return List.copyOf(engine.warnings);
    }
    private static final class Engine {
        final Path root, producer; final WhatsHapRequest.Request request; final WhatsHapRuntime.Bound runtime; final Runnable check;
        final long started; final Pin producerPin; final List<Captured> captured = new ArrayList<>();
        final Map<Path, Pin> immutable = new LinkedHashMap<>(); final List<String> warnings = new ArrayList<>(); long inputBytes; int serial, analysisCommands;
        Engine(Path root, WhatsHapRequest.Request request, WhatsHapRuntime.Bound runtime, Runnable check, long started, Path producer, Pin producerPin) {
            this.root=root; this.request=request; this.runtime=runtime; this.check=check; this.started=started; this.producer=producer; this.producerPin=producerPin;
        }
        Path capture(Path source, Path target) throws IOException {
            check.run(); if (source.startsWith(root)) throw new IOException("Original inputs must exist outside the NEW owned output");
            long maximum = Math.min(request.limits().fileBytes(), request.limits().inputBytes()-inputBytes);
            if (maximum < 0) throw new IOException("Complete original input cohort exceeds byte capacity");
            Identity original = identity(source, maximum, check); NextflowProcess.checkCapacity(root, request.limits().process(), original.pin().bytes(), 1);
            try (var in=Files.newInputStream(source);var out=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)) {
                long bytes=0;byte[] buffer=new byte[65536];for(int n;(n=in.read(buffer))>=0;){check.run();bytes=Math.addExact(bytes,n);if(bytes>original.pin().bytes())throw new IOException("Original input grew during capture");out.write(buffer,0,n);}
                if(bytes!=original.pin().bytes())throw new IOException("Original input shrank during capture");
            }
            if(!original.equals(identity(source,maximum,check))||!original.pin().equals(pin(target,maximum,check)))throw new IOException("Original complete input changed during capture");
            captured.add(new Captured(source,original,target));inputBytes=Math.addExact(inputBytes,original.pin().bytes());return target;
        }
        void freeze(Path path)throws IOException { immutable.put(path,pin(path,request.limits().fileBytes(),check)); }
        void verify()throws IOException {
            check.run();runtime.verify(check);if(!pin(producer,1000000000,check).equals(producerPin))throw new IOException("Actual producing JAR changed");
            for(var file:captured)if(!file.identity.equals(identity(file.original,file.identity.pin().bytes(),check))||!file.identity.pin().equals(pin(file.copy,file.identity.pin().bytes(),check)))throw new IOException("Original or captured complete input changed");
            for(var file:immutable.entrySet())if(!file.getValue().equals(pin(file.getKey(),request.limits().fileBytes(),check)))throw new IOException("Earlier original stage output or packaged transport helper changed");
            NextflowProcess.checkCapacity(root,request.limits().process(),0,0);
        }
        NextflowProcess.Result run(String name,List<String> command,Path cwd,boolean probe)throws IOException {
            long remaining=request.limits().wallMillis()-(System.nanoTime()-started)/1000000;if(remaining<1)throw new IOException("Complete cohort wall capacity exceeded");
            var p=request.limits().process();var limits=new NextflowProcess.Limits(Math.min(p.wallMillis(),remaining),p.addressSpaceBytes(),p.cpuSeconds(),p.fileBytes(),p.openFiles(),p.workspaceBytes(),p.fileCount(),p.processes(),p.threads(),p.sampledRssBytes(),p.monitorMillis());
            try{return NextflowProcess.executeSessionEnvironment(command,runtime.environment(root),root.resolve("processes").resolve(String.format(Locale.ROOT,"%06d-%s",++serial,name)),cwd,root,limits,this::verify,check);}
            catch(NextflowProcess.UnexpectedExit failed){if(probe&&failed.exitCode==3)throw new NextflowProcess.Unavailable("Original host load prerequisite missing/forbidden; inspect "+failed.work);throw failed;}
        }
        List<String> helper(Path helper,String... arguments) {var command=new ArrayList<>(List.of(runtime.python().toString(),"-I","-B",helper.toString()));command.addAll(List.of(arguments));return List.copyOf(command);}
        void probes(Path helper)throws IOException {
            var result=run("probe-load",helper(helper,"probe"),root.resolve("workspace"),true);var d=object(json(result.stdout(),1000000));
            if(!text(d.get("status")).equals("LOADED_ORIGINAL_RUNTIME_PREREQUISITES")||!text(d.get("python_version")).equals("3.11.11")||!text(d.get("implementation")).equals("CPython")||!text(d.get("prefix")).equals(runtime.root().resolve("venv").toString()))throw new NextflowProcess.Unavailable("Live exact original interpreter/load profile differs; use permitted separate setup without changing versions");
            var versions=object(d.get("versions"));var profiles=object(SimpleJson.parse(utf8(WhatsHapRuntime.asset("PROFILES.json"))));var specs=object(profiles.get("wheels"));
            var required=new HashSet<>(strings(profiles.get("common_wheels")));required.add("whatshap");if(!versions.keySet().equals(required))throw new IOException("Live complete original dependency population differs");
            for(String name:required){String key=name.equals("whatshap")?"whatshap-"+request.edition():name;if(!text(versions.get(name)).equals(text(object(specs.get(key)).get("version"))))throw new NextflowProcess.Unavailable("Live original dependency version differs: "+name);}
            var banner=run("probe-version",runtime.command("--version"),root.resolve("workspace"),true);
            if(!utf8(bytes(banner.stdout(),1000000)).strip().equals(request.edition()))throw new NextflowProcess.Unavailable("Live original WhatsHap version differs from explicit edition");
        }
        Object executeTask(Prepared prepared,Path helper)throws IOException {
            check.run();var task=prepared.task;Path variants=prepared.variants;var result=new LinkedHashMap<String,Object>();result.put("task_id",task.id());result.put("input_variants",vcfSummary(prepared.variantInspection));
            result.put("reference_allele_policy",request.referencePolicy());result.put("reference_checked_rows",prepared.referenceInspection.checkedRows());result.put("reference_mismatch_rows",prepared.referenceInspection.mismatchRows());
            var inspected=new ArrayList<Object>();for(var alignment:prepared.inspections)inspected.add(alignmentSummary(alignment));result.put("input_alignments",inspected);
            if(request.operation().phase()) {
                Path output=prepared.directory.resolve("phased.vcf"),reads=prepared.directory.resolve("phase-reads.tsv");var options=task.phase();
                var argv=new ArrayList<>(runtime.command("phase","--algorithm","whatshap","--tag","PS","--mapping-quality",Integer.toString(options.mappingQuality()),"--internal-downsampling",Integer.toString(options.downsampling()),"--output",output.toString(),"--output-read-list",reads.toString()));
                reference(argv,prepared.fasta);if(options.onlySnvs())argv.add("--only-snvs");if(options.ignoreReadGroups())argv.add("--ignore-read-groups");argv.add(variants.toString());for(Path bam:prepared.alignments)argv.add(bam.toString());
                run("phase",argv,prepared.directory,false);analysisCommands++;
                var comparison=WhatsHapVariants.compareTrustedPhase(variants,output,request.limits().vcf(),check);
                long readRows=WhatsHapTables.phase(reads,prepared.variantInspection.samples(),prepared.alignments.size(),request.limits().reportRows(),request.limits().lineCharacters(),check);
                freeze(output);freeze(reads);result.put("phased_variants",vcfSummary(comparison.output()));result.put("non_phasing_serialization_difference_rows",comparison.nonPhasingSerializationDifferenceRows());result.put("phase_read_report_rows",readRows);result.put("phased_vcf",relative(output));variants=output;
                if(comparison.output().phasedHeterozygotes()==0)warnings.add(task.id()+": original phase returned zero phased heterozygotes. Inspect original stderr and read-group/sample matching; this is not biological absence or accuracy evidence.");
            }
            if(request.operation().tag()) {
                Path plain=prepared.directory.resolve("tag-input.vcf"),compressed=prepared.directory.resolve("tag-input.vcf.gz");
                Pin decoded=WhatsHapTransport.decoded(variants,null,request.limits().decodedVcfBytes(),check);
                NextflowProcess.checkCapacity(root,request.limits().process(),decoded.bytes(),1);
                if(!WhatsHapTransport.decoded(variants,plain,request.limits().decodedVcfBytes(),check).equals(decoded))throw new IOException("Complete VCF changed during decoded transport capture");freeze(plain);
                run("whole-vcf-bgzf-tabix",helper(helper,"index","--input",plain.toString(),"--output",compressed.toString()),prepared.directory,false);
                if(!WhatsHapTransport.decoded(compressed,null,request.limits().decodedVcfBytes(),check).equals(decoded))throw new IOException("Original PySAM transport changed complete decoded VCF bytes");
                WhatsHapTransport.verifyIndex(compressed,Path.of(compressed+".tbi"),request.limits().variants(),request.limits().contigs(),request.limits().lineCharacters(),check);freeze(compressed);freeze(Path.of(compressed+".tbi"));
                var tagged=new ArrayList<Object>();int number=0;
                for(Path bam:prepared.alignments) {
                    Path output=prepared.directory.resolve(String.format(Locale.ROOT,"tagged-%06d.bam",++number)),list=prepared.directory.resolve(String.format(Locale.ROOT,"haplotags-%06d.tsv",number));var options=task.tag();
                    var argv=new ArrayList<>(runtime.command("haplotag","--output",output.toString(),"--output-haplotag-list",list.toString(),"--linked-read-distance-cutoff",Integer.toString(options.linkedDistance()),"--output-threads","1"));reference(argv,prepared.fasta);
                    if(options.ignoreReadGroups())argv.add("--ignore-read-groups");if(options.supplementary())argv.add("--tag-supplementary");if(options.ignoreLinkedReads())argv.add("--ignore-linked-read");argv.add(compressed.toString());argv.add(bam.toString());
                    run("haplotag",argv,prepared.directory,false);analysisCommands++;
                    var compared=WhatsHapAlignments.compareTagged(bam,output,prepared.fasta,prepared.reference,request.limits().bam(),options.supplementary(),check);
                    long rows=WhatsHapTables.haplotag(list,output,request.limits().reportRows(),request.limits().lineCharacters(),check);
                    if(rows!=compared.primaryTagged()+compared.primaryUntagged())throw new IOException("Complete haplotag report/primary record population differs");freeze(output);freeze(list);
                    tagged.add(Map.of("alignment",number,"bam",relative(output),"report",relative(list),"records",compared.records(),"mapped",compared.mapped(),"unmodified_unmapped",compared.unmodifiedUnmapped(),"primary_tagged",compared.primaryTagged(),"supplementary_tagged",compared.supplementaryTagged(),"primary_untagged",compared.primaryUntagged(),"report_rows",rows));
                    if(compared.primaryTagged()+compared.supplementaryTagged()==0)warnings.add(task.id()+": haplotag alignment "+number+" has zero assigned reads; inspect source diagnostics. No biological absence is inferred.");
                }
                result.put("tagged_alignments",tagged);result.put("complete_decoded_vcf_transport_preserved",true);
            }
            verify();return result;
        }
        String relative(Path path){return root.relativize(path).toString().replace('\\','/');}
        Object inputManifest(){var result=new ArrayList<Object>();for(var file:captured)result.add(Map.of("source",file.original.toString(),"captured",relative(file.copy),"bytes",file.identity.pin().bytes(),"sha256",file.identity.pin().sha256()));return result;}
    }
    private static void reference(List<String> argv,Path fasta){if(fasta==null)argv.add("--no-reference");else argv.addAll(List.of("--reference",fasta.toString()));}
    static Map<String,Object> vcfSummary(WhatsHapVariants.Inspection value) {
        var out=new LinkedHashMap<String,Object>();out.put("samples",value.samples());out.put("variants",value.variants());out.put("genotypes",value.genotypeCalls());out.put("phased_heterozygotes",value.phasedHeterozygotes());out.put("unphased_heterozygotes",value.unphasedHeterozygotes());out.put("haploid_calls",value.haploidCalls());out.put("homozygotes",value.homozygotes());out.put("missing_calls",value.missingCalls());out.put("partially_missing_calls",value.partiallyMissingCalls());out.put("phased_heterozygotes_without_PS",value.phasedHeterozygotesWithoutPS());out.put("ordered_variant_sha256",value.orderedVariantSha256());out.put("raw_genotype_phase_sha256",value.rawGenotypePhaseSha256());return out;
    }
    static Map<String,Object> alignmentSummary(WhatsHapAlignments.Inspection value) {
        var out=new LinkedHashMap<String,Object>();out.put("format",value.format());out.put("records",value.records());out.put("mapped",value.mapped());out.put("unmapped",value.unmapped());out.put("samples",value.reportedSamples());out.put("records_without_RG",value.recordsWithoutRG());out.put("records_without_SM",value.recordsWithoutSM());out.put("mapped_records_by_sample",value.mappedRecordsBySample());out.put("verified_reference_M5",value.verifiedReferenceM5());out.put("unassessed_reference_M5",value.referenceM5Unassessed());out.put("complete_per_contig_mapped_index_populations_verified",value.completePerContigMappedIndexPopulationsVerified());out.put("ordered_records_sha256",value.orderedRecordsSha256());out.put("unmapped_records_with_nonstandard_mapping_fields_retained",value.unmappedRecordsWithNonstandardMappingFields());return out;
    }
}
