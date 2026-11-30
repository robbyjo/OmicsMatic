/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.FastaSequenceIndex;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.BismarkCytosines;
import org.jlinalg.sequence.FastaIndexes;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete native report-cohort audit; upstream mapping admission remains separate. */
public final class BismarkToolsCli {
    private BismarkToolsCli() { }
    static final String MAPPING_ACTION="Read root WARNINGS.md, FAILURE.json and every original process stdout/stderr ledger. Missing, forbidden or unqualified exact runtimes: SKIP3/exit3; skip dependent analysis and use separate permitted setup or request exact offline prerequisites. Analysis never installs/downloads software and never enables local WSL. Invalid input, source/runtime integrity, process, numeric or complete-cohort capacity failure: FAIL2/exit2; no completed prefix is admitted. Preserve original/captured inputs and raw/partial/failed outputs. Use a NEW output path after diagnosis; never patch upstream, refresh old bindings, rename biological IDs, subset inputs or silently change scientific parameters. This workflow runs original Bismark mapping and per-sample deduplication before explicitly declared same-cell-type replicate groups, followed by original extraction and complete native checks. It does not infer preprocessing, biological sample independence, lambda conversion or paper-specific QC; the YAP one/two-pass framework remains separate. No execution-history authentication or whole-paper reproduction is claimed.";
    static final String ACTION="Read WARNINGS.md and FAILURE.json. FAIL2/exit2 means no complete report-cohort result; correct the original data, reference, index, declared coordinate/context population or capacity and use a NEW output directory. Never drop input pairs or repair source rows. The audit compares every declared coverage/genome-wide pair and every eligible reference site, including uncovered zeros. Boundary calls without a full original three-base context remain explicitly unassessed in cross-report reconciliation. Zero calls are not biological absence. This native command does not execute Bismark, fit methylation models, establish donor/reference provenance or verify execution history. Original mapping/deduplication and the deposited YAP two-pass workflow remain separate pending qualifications. Setup is a separate opt-in action; analysis never downloads or installs software. Missing or forbidden setup prerequisites require SKIP3 and skipping dependent upstream analysis; keep local WSL disabled.";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean mapping=false;
        try {
            if(args.length==0||args.length==1&&args[0].equals("--help")) {
                emit(out,"Bismark development workflows:\njava -cp omicsmatic.jar org.jlinalg.cli.BismarkToolsCli --request MAPPING_REQUEST.json --out NEW_DIRECTORY\njava -cp omicsmatic.jar org.jlinalg.cli.BismarkToolsCli --audit-request REPORT_REQUEST.json --out NEW_DIRECTORY\njava -cp omicsmatic.jar org.jlinalg.cli.BismarkToolsCli --export-setup NEW_DIRECTORY\nMAPPING: "+MAPPING_ACTION+"\nNATIVE REPORT AUDIT: "+ACTION);return out.checkError()?2:0;
            }
            if(args.length==2&&args[0].equals("--export-setup")) {
                owned=newDirectory(Path.of(args[1]));exportSetup(owned);emit(out,"Separate setup exported; no installation or analysis: "+owned);return out.checkError()?2:0;
            }
            var options=new LinkedHashMap<String,String>();
            for(int i=0;i<args.length;i+=2)if(i+1>=args.length||!Set.of("--request","--audit-request","--out").contains(args[i])||options.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Require unique typed Bismark option/value pairs");
            mapping=options.containsKey("--request");if(!options.keySet().equals(Set.of(mapping?"--request":"--audit-request","--out")))throw new IOException("Require exactly --request or --audit-request and NEW --out");
            owned=newDirectory(Path.of(options.get("--out")));
            if(mapping)BismarkMappingWorkflow.execute(Path.of(options.get("--request")).toAbsolutePath().normalize(),owned,()->{});else audit(Path.of(options.get("--audit-request")).toAbsolutePath().normalize(),owned,()->{});
            emit(out,(mapping?"Complete declared original Bismark cohort passed: ":"Complete declared native Bismark report cohort passed: ")+owned+"\n"+(mapping?MAPPING_ACTION:ACTION));return out.checkError()?2:0;
        }catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String action=mapping?MAPPING_ACTION:ACTION;
            if(owned!=null)try {
                writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"required_action",action,"complete_cohort",false));
                Files.writeString(owned.resolve("WARNINGS.md"),(code==3?"SKIP3 - ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+failure+"\n\n"+action+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }catch(Exception reporting){failure.addSuppressed(reporting);}
            emit(err,(code==3?"SKIP3 - ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+failure+"\n"+action);return code;
        }
    }
    private static void emit(PrintStream stream,String value){stream.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
    private static Path newDirectory(Path supplied)throws IOException {
        Path path=supplied.toAbsolutePath().normalize();if(path.getParent()==null||!path.getParent().toRealPath().equals(path.getParent()))throw new IOException("Require NEW output with existing canonical parent");return path.getFileSystem().supportedFileAttributeViews().contains("posix")?Files.createDirectory(path,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------"))):Files.createDirectory(path);
    }
    private record Captured(Path source,Identity identity,Path captured) { }
    private static Captured capture(Path source,Path target,long maximum,Runnable check)throws IOException {
        Identity before=identity(source,maximum,check);Files.copy(source,target);Identity after=identity(source,maximum,check);
        if(!before.equals(after)||!before.pin().equals(pin(target,maximum,check)))throw new IOException("Original report/reference changed during whole-file capture");
        return new Captured(source,before,target);
    }
    private static Path input(Object value)throws IOException {
        Path path=Path.of(text(value));if(!path.isAbsolute()||!path.normalize().equals(path)||!path.toRealPath().equals(path))throw new IOException("Require absolute canonical unlinked original input: "+path);return path;
    }
    private static String id(Object value)throws IOException {
        String name=text(value);if(!name.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,127}"))throw new IOException("Require explicit unique report-pair ID using letters, numbers, dot, underscore or hyphen");return name;
    }
    private static BismarkCytosines.Coordinates coordinates(Object value)throws IOException {
        try{return BismarkCytosines.Coordinates.valueOf(text(value));}catch(IllegalArgumentException bad){throw new IOException("Require explicit ONE_BASED or ZERO_BASED coordinates",bad);}
    }
    static BismarkCytosines.Release release(Object value)throws IOException {
        return switch(text(value)){case "0.16.2"->BismarkCytosines.Release.BISMARK_0_16_2;case "0.20.0"->BismarkCytosines.Release.BISMARK_0_20_0_TAG;case "0.20.1"->BismarkCytosines.Release.BISMARK_0_20_1;default->throw new IOException("Require exact bismark_release_tag 0.16.2,0.20.0 or0.20.1; bare paper version0.20 is not exact");};
    }
    static void audit(Path supplied,Path root,Runnable check)throws IOException {
        var captured=new ArrayList<Captured>();Captured request=capture(supplied,root.resolve("request.json"),5_000_000,check);captured.add(request);
        var metadata=object(json(request.captured,5_000_000));keys(metadata,"schema_version","reference","coordinates","contexts","limits","report_pairs");integer(metadata.get("schema_version"),2,2);
        var limits=object(metadata.get("limits"));keys(limits,"report_pairs","records_per_report","file_bytes","total_input_bytes","contig_bases");
        long maxPairs=integer(limits.get("report_pairs"),1,10000),maxRecords=integer(limits.get("records_per_report"),0,Long.MAX_VALUE),maxFile=integer(limits.get("file_bytes"),1,1_000_000_000_000L),maxTotal=integer(limits.get("total_input_bytes"),1,1_000_000_000_000L),maxContig=integer(limits.get("contig_bases"),1,Integer.MAX_VALUE);
        var pairs=list(metadata.get("report_pairs"));if(pairs.isEmpty()||pairs.size()>maxPairs)throw new IOException("Whole declared report-pair cohort is empty or over explicit capacity");
        var convention=object(metadata.get("coordinates"));keys(convention,"coverage","genome_wide");var coverageCoordinates=coordinates(convention.get("coverage"));var genomeCoordinates=coordinates(convention.get("genome_wide"));
        BismarkCytosines.Contexts contexts;try{contexts=BismarkCytosines.Contexts.valueOf(text(metadata.get("contexts")));}catch(IllegalArgumentException bad){throw new IOException("Require explicit CG_ONLY or ALL_CX reference population",bad);}
        var reference=object(metadata.get("reference"));keys(reference,"fasta","fai");Path sourceFasta=input(reference.get("fasta")),sourceFai=input(reference.get("fai"));
        var sources=new LinkedHashMap<String,Path>();sources.put("reference.fa",sourceFasta);sources.put("reference.fa.fai",sourceFai);var names=new ArrayList<String>();var releases=new ArrayList<BismarkCytosines.Release>();var ids=new HashSet<String>();int serial=0;
        for(Object item:pairs) {
            var pair=object(item);keys(pair,"id","coverage","genome_wide","bismark_release_tag");String name=id(pair.get("id"));if(!ids.add(name))throw new IOException("Duplicate explicit report-pair ID");names.add(name);releases.add(release(pair.get("bismark_release_tag")));
            String prefix=String.format(Locale.ROOT,"pair-%06d-",++serial);sources.put(prefix+"coverage",input(pair.get("coverage")));sources.put(prefix+"genome",input(pair.get("genome_wide")));
        }
        long total=request.identity.pin().bytes();for(Path path:sources.values()){long size=Files.size(path);if(size>maxFile||size>maxTotal-total)throw new IOException("Whole input cohort exceeds explicit complete-file/total capacity; no subset admitted");total+=size;}
        Path inputs=Files.createDirectory(root.resolve("inputs"));var identities=new TreeMap<String,Object>();identities.put("request.json",request.identity.pin());
        long capturedBytes=request.identity.pin().bytes();
        for(var entry:sources.entrySet()) {Captured copy=capture(entry.getValue(),inputs.resolve(entry.getKey()),Math.min(maxFile,maxTotal-capturedBytes),check);capturedBytes=Math.addExact(capturedBytes,copy.identity.pin().bytes());captured.add(copy);identities.put("inputs/"+entry.getKey(),copy.identity.pin());}
        Path fasta=inputs.resolve("reference.fa"),fai=inputs.resolve("reference.fa.fai");FastaIndexes.validate(fasta,fai);var dictionary=new SAMSequenceDictionary();
        for(var sequence:new FastaSequenceIndex(fai)) {if(sequence.getSize()>maxContig)throw new IOException("Whole reference contig exceeds declared complete-contig capacity");dictionary.addSequence(new SAMSequenceRecord(sequence.getContig(),Math.toIntExact(sequence.getSize())));}
        var results=new ArrayList<Object>();var warnings=new ArrayList<String>();serial=0;
        for(String name:names) {
            check.run();String prefix=String.format(Locale.ROOT,"pair-%06d-",++serial);
            var release=releases.get(serial-1);
            var coverage=BismarkCytosines.inspectCoverage(inputs.resolve(prefix+"coverage"),fasta,dictionary,coverageCoordinates,contexts,release,maxRecords,maxFile,maxContig,check);
            var genome=BismarkCytosines.inspectGenomeWide(inputs.resolve(prefix+"genome"),fasta,dictionary,genomeCoordinates,contexts,release,maxRecords,maxFile,maxContig,check);
            BismarkCytosines.reconcile(coverage,genome);results.add(Map.of("id",name,"release_profile",release,"coverage",summary(coverage),"genome_wide",summary(genome),"per_site_reconciliation","PASS_COMPLETE_SOURCE_ELIGIBLE_COVERED_POPULATION"));
            if(coverage.boundaryRowsWithoutThreeBaseContext()>0)warnings.add(name+": "+coverage.boundaryRowsWithoutThreeBaseContext()+" boundary coverage rows retained; three-base contexts and cross-report counts at those sites remain unassessed under original source rules.");
            if(coverage.records()==0)warnings.add(name+": zero covered rows; this does not establish biological absence.");
            if(coverage.sourceExcludedBoundaryRows()>0)warnings.add(name+": "+coverage.sourceExcludedBoundaryRows()+" covered final-base calls retained but absent from the original0.20 genome-wide report by its explicit boundary rule; per-site reconciliation at those calls remains unassessed.");
            if(release==BismarkCytosines.Release.BISMARK_0_20_0_TAG)warnings.add(name+": original tag0.20.0 mapper banner isv0.19.1; exact paper patch remains unresolved. The original source's final-base exclusion is preserved.");
        }
        for(Captured file:captured)if(!file.identity.equals(identity(file.source,file.identity.pin().bytes(),check))||!file.identity.pin().equals(pin(file.captured,file.identity.pin().bytes(),check)))throw new IOException("Original or captured input changed during complete-cohort audit");
        if(contexts==BismarkCytosines.Contexts.CG_ONLY)warnings.add("CG_ONLY explicitly excludes non-CG sites; no ALL_CX claim.");
        writeJson(root.resolve("INPUTS.json"),identities);writeJson(root.resolve("REPORTS.json"),results);
        Files.writeString(root.resolve("WARNINGS.md"),"NATIVE REPORT AUDIT ONLY\n\n"+ACTION+"\n\n"+String.join("\n",warnings)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("COMPLETED.json"),Map.of("status","COMPLETE_NATIVE_BISMARK_REPORT_COHORT_AUDIT","report_pairs",results.size(),"contexts",contexts,"warnings",warnings,"upstream_execution_performed",false,"upstream_adapter_qualified",false,"saved_execution_history_authenticated",false,"whole_goal_complete",false));
    }
    static Map<String,Object> summary(BismarkCytosines.Summary value) {
        var populations=new TreeMap<String,Object>();value.coveredPopulations().forEach((name,witness)->populations.put(name,Map.of("sites",witness.sites(),"sha256",witness.sha256())));
        return Map.of("records",value.records(),"methylated",value.methylated(),"unmethylated",value.unmethylated(),"zero_coverage_sites",value.zeroCoverageSites(),"boundary_rows_without_three_base_context",value.boundaryRowsWithoutThreeBaseContext(),"contexts",value.contexts(),"canonical_records_sha256",value.canonicalRecordsSha256(),"covered_populations",populations,"source_excluded_boundary_rows",value.sourceExcludedBoundaryRows());
    }
    private static void exportSetup(Path root)throws IOException {
        var manifest=new TreeMap<String,Object>();
        for(String name:List.of("PROFILES.json","prepare_runtime.py","mapping-request-example.json","LICENSE-Bismark.txt","LICENSE-bowtie-1.3.1.txt","LICENSE-bowtie2-2.3.0.txt","LICENSE-bowtie2-2.4.1.txt",
                "LICENSE-samtools-1.9-source-LICENSE.txt","LICENSE-samtools-1.9-source-htslib-1.9_LICENSE.txt","LICENSE-samtools-1.9-source-lz4_LICENSE.txt",
                "LICENSE-tbb-2020.3-tbb_LICENSE.txt","LICENSE-tbb-2020.3-tbb_third-party-programs.txt.txt","LICENSE-tbb-2020.3-pstl_LICENSE.txt.txt","LICENSE-tbb-2020.3-pstl_third-party-programs.txt.txt")) {
            byte[] bytes;try(var stream=BismarkToolsCli.class.getResourceAsStream("/org/jlinalg/omics/bismark/"+name)){if(stream==null)throw new IOException("Packaged Bismark setup resource missing: "+name);bytes=stream.readAllBytes();}
            Files.write(root.resolve(name),bytes,StandardOpenOption.CREATE_NEW);manifest.put(name,Map.of("bytes",bytes.length,"sha256",sha(bytes)));
        }
        Files.writeString(root.resolve("SETUP.txt"),"SEPARATE ORIGINAL BISMARK SETUP ONLY\n\nUse an already permitted Linux x86_64 environment. Keep local WSL disabled. No user analysis was performed.\n\nWhere downloads/install are permitted:\npython3 -B prepare_runtime.py --bismark 0.16.2 --aligner bowtie2-2.4.1 --out /private/NEW_runtime --allow-download\n\nOffline: replace --allow-download with --offline-directory /exact/archives. Name each complete original archive <package-key>.archive, using the bytes and SHA-256 in PROFILES.json. Read original complete package licences before use.\n\nIf downloads/install or prerequisites are unavailable, skip the dependent upstream analysis (SKIP3) and request exact offline inputs from the administrator. Setup checks payloads and version/load probes only; it does not qualify mapping, the native adapter or the paper-specific YAP two-pass workflow.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_BISMARK_SETUP_ONLY","installation_performed",false,"analysis_performed",false,"files",manifest));
    }
}
