/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Genuine original full annotation/scoring DAG and independent native audit. Bundle admission is separate. */
final class CaddPredictionWorkflow {
    private CaddPredictionWorkflow() { }
    static final String IMAGE_URI="https://depot.galaxyproject.org/singularity/samtools:1.15.1--h1170115_0";
    private static final Pin GUARD=new Pin(4701,"e8e7053e598e0318867b59463d26ad803838a16bbe951a18bd69f7c325144fb5");
    private static final Pin EXPORT=new Pin(6840,"59bb3bc8b758f5112c0270e2794f290aae59dc73cd40e6ad00d7c6fd67d7ea64");
    private static final String CONDARC="solver: classic\noffline: true\nnotify_outdated_conda: false\nauto_update_conda: false\nchannels:\n  - conda-forge\n  - bioconda\nchannel_priority: strict\n";
    record Plan(List<String> source,List<String> export,Map<String,String> environment) {
        Plan {source=List.copyOf(source);export=List.copyOf(export);environment=Map.copyOf(environment);}
    }
    record Result(Path captures,CaddPredictionInput.Result input,Map<String,Object> audit) { }

    /** The caller owns a NEW output root and retains failures. This method never installs or repairs prerequisites. */
    static Result execute(Path requestFile,Path supplied,Runnable cancellation)throws IOException {
        CaddPredictionRuntime.linux();Path root=supplied.toAbsolutePath().normalize();directory(root);
        CaddPredictionRuntime.originalShellPrefix(root);
        Pin requestPin=copy(requestFile,root.resolve("request.json"),4194304,cancellation);
        var request=CaddPredictionRequest.read(root.resolve("request.json"));
        Path captures=Files.createDirectory(root.resolve("captures"));
        Path input=Path.of(request.input());CaddPredictionRuntime.require(input,"complete original input VCF");
        Pin inputPin=copy(input,captures.resolve("input.vcf"),request.fileBytes(),cancellation);
        var prepared=CaddPredictionInput.prepare(captures.resolve("input.vcf"),root.resolve("input-ledger"),request.inputLimits(),cancellation);
        writeJson(root.resolve("input-statistics.json"),statistics(prepared.statistics()));
        if(prepared.statistics().malformedSourceOmittedRows()!=0)throw new IOException("Original source silently omits malformed input rows. Retain every original row and ledger; no complete prediction admitted. Resolve the input format explicitly before a new analysis.");
        if(prepared.statistics().eligibleAlleles()==0)throw new IOException("No source-eligible original allele is available for complete CADD prediction; source omissions are unassessable, and supply no negative biological evidence.");
        var runtime=CaddPredictionRuntime.load(request.runtime());var reference=CaddPredictionReference.load(request.reference());
        if(!reference.snapshot().catalog().assembly().equals(request.assembly()))throw new IOException("Explicit prediction and complete reference assemblies differ; no assembly conversion or substitution");
        for(Path external:List.of(input,requestFile,runtime.source(),runtime.science(),runtime.engine(),runtime.manager(),runtime.containers(),runtime.image(),runtime.setupFile(),reference.snapshot().root(),reference.manifest()))
            if(external.startsWith(root)||root.startsWith(external))throw new IOException("Owned prediction output must be disjoint from original inputs, trusted setup records, full references and all runtime/source prefixes: "+external);
        Path mount=runtime.source().resolve("data/annotations/"+request.assembly()+"_v1.6");
        CaddPredictionRuntime.require(mount,"preprepared empty original reference bind mountpoint");directory(mount);
        try(var members=Files.list(mount)){if(members.findAny().isPresent())throw new IOException("Original reference bind mountpoint is not empty; no host data is hidden or removed");}
        Path bindings=Files.createDirectory(root.resolve("bindings"));
        copy(runtime.setupFile(),bindings.resolve("runtime.json"),67108864,cancellation);copy(runtime.payloadFile(),bindings.resolve("runtime-payloads.json"),67108864,cancellation);
        copy(reference.manifest(),bindings.resolve("reference.json"),67108864,cancellation);copy(reference.snapshotFile(),bindings.resolve("reference-snapshot.json"),67108864,cancellation);
        writeJson(root.resolve("execution-bindings.json"),Map.of("schema_version",1,"output_root",root.toString()));
        Path work=Files.createDirectory(root.resolve("work"));
        for(String name:List.of("bin","home","tmp","cache","journal","conda-packages","apptainer-cache","apptainer-tmp"))Files.createDirectory(work.resolve(name));
        Files.writeString(work.resolve("home/.condarc"),CONDARC,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW);
        Path guard=work.resolve("bin/conda");Files.write(guard,CaddPredictionProfiles.resource("conda_guard.py",GUARD),StandardOpenOption.CREATE_NEW);
        Files.setPosixFilePermissions(guard,java.nio.file.attribute.PosixFilePermissions.fromString("rwxr-xr-x"));
        Files.write(work.resolve("export_scoring_evidence.py"),CaddPredictionProfiles.resource("export_scoring_evidence.py",EXPORT),StandardOpenOption.CREATE_NEW);
        writeJson(work.resolve("analysis-guard.json"),Map.of("schema_version",1,"manager",runtime.manager().resolve("bin/conda").toString(),"manager_pin",pin(runtime.manager().resolve("bin/conda"),1048576,cancellation),"journal",work.resolve("journal").toString(),"allow_create",false,"allowed_conda_root",runtime.source().resolve("envs/conda").toString(),"pin_file_pin",pin(runtime.source().resolve("envs/environment_minimal.linux-64.pin.txt"),1048576,cancellation),"expected_environment",runtime.science().toString()));
        boolean compressed=gzip(captures.resolve("input.vcf"));Path sourceInput=work.resolve(compressed?"whole.vcf.gz":"whole.vcf");
        copy(captures.resolve("input.vcf"),sourceInput,request.fileBytes(),cancellation);
        writeJson(work.resolve("images.json"),Map.of("schema_version",1,"images",Map.of(IMAGE_URI,runtime.image().toString())));
        var containers=new NfcoreContainerSet(runtime.containers(),work.resolve("images.json"),Files.createDirectory(root.resolve("container-health")),request.process(),CaddPredictionProfiles.RESOURCE+"IMAGES.json",CaddPredictionProfiles.IMAGES);containers.health();
        var bound=new TreeMap<Path,Pin>();
        for(Path file:List.of(root.resolve("request.json"),captures.resolve("input.vcf"),sourceInput,prepared.prepared(),prepared.originalRows(),prepared.alleleLedger(),work.resolve("bin/conda"),work.resolve("export_scoring_evidence.py"),work.resolve("analysis-guard.json"),work.resolve("home/.condarc"),work.resolve("images.json")))bound.put(file,pin(file,Math.max(request.fileBytes(),request.outputBytes()),cancellation));
        for(String name:List.of("runtime.json","runtime-payloads.json","reference.json","reference-snapshot.json"))bound.put(bindings.resolve(name),pin(bindings.resolve(name),67108864,cancellation));
        bound.put(root.resolve("execution-bindings.json"),pin(root.resolve("execution-bindings.json"),1048576,cancellation));
        NextflowProcess.Check phase=()->{
            cancellation.run();containers.verify();runtime.verify();reference.verifyMetadata();
            if(!pin(requestFile,4194304,cancellation).equals(requestPin)||!pin(input,request.fileBytes(),cancellation).equals(inputPin))throw new IOException("Original prediction request/input changed during analysis");
            for(var item:bound.entrySet())if(!pin(item.getKey(),Math.max(request.fileBytes(),request.outputBytes()),cancellation).equals(item.getValue()))throw new IOException("Changed bound full input, ledger, request or execution helper: "+item.getKey());
        };
        phase.verify();writeJson(root.resolve("reference-before-started.json"),Map.of("status","READING_EVERY_REFERENCE_BYTE_BEFORE_SOURCE_EXECUTION","reference_identity",reference.snapshot().catalog().identity()));
        reference.verifyFull();writeJson(root.resolve("reference-before-completed.json"),Map.of("status","PASS_COMPLETE_REFERENCE_SHA256_AND_NAMESPACE_BEFORE_SOURCE_EXECUTION","reference_identity",reference.snapshot().catalog().identity()));
        var plan=plan(work.toString(),runtime.source().toString(),runtime.science().toString(),runtime.engine().toString(),runtime.manager().toString(),runtime.containers().toString(),runtime.image().toString(),reference.snapshot().root().toString(),request.assembly(),request.annotations(),request.rows());
        writeJson(root.resolve("execution-plan.json"),Map.of("source",plan.source(),"export",plan.export(),"environment",plan.environment(),"mode","PREDICT_ALL","analysis_installs_allowed",false));
        bound.put(root.resolve("execution-plan.json"),pin(root.resolve("execution-plan.json"),1048576,cancellation));
        var source=NfcoreProcess.executeSession(plan.source(),plan.environment(),root.resolve("source-process"),work,root,request.process(),phase,cancellation);
        var exported=NfcoreProcess.executeSession(plan.export(),plan.environment(),root.resolve("export-process"),work,root,request.process(),phase,cancellation);
        if(source.exitCode()!=0||exported.exitCode()!=0||!source.ownedLiveAfterCleanup().isEmpty()||!exported.ownedLiveAfterCleanup().isEmpty())throw new IOException("Original full source/export processes have no clean terminal success; no analysis admitted");
        phase.verify();capture(work,runtime.source(),captures,request,cancellation);
        if(Files.mismatch(prepared.prepared(),captures.resolve("source-prepared.vcf"))!=-1)throw new IOException("A complete original source-preparation byte differs from the native full original-input ledger; retain source behavior and admit no result");
        var audit=CaddPredictionAudit.run(captures,root.resolve("native-audit"),request.assembly(),request.annotations(),request.audit(),cancellation);
        phase.verify();writeJson(root.resolve("reference-after-started.json"),Map.of("status","READING_EVERY_REFERENCE_BYTE_AFTER_SOURCE_EXECUTION_AND_NATIVE_AUDIT","reference_identity",reference.snapshot().catalog().identity()));
        reference.verifyFull();phase.verify();writeJson(root.resolve("reference-after-completed.json"),Map.of("status","PASS_COMPLETE_REFERENCE_SHA256_AND_NAMESPACE_AFTER_SOURCE_EXECUTION_AND_NATIVE_AUDIT","reference_identity",reference.snapshot().catalog().identity()));
        writeJson(root.resolve("WORKFLOW-COMPLETED.json"),Map.of("status","ORIGINAL_SOURCE_EXECUTION_AND_NATIVE_AUDIT_COMPLETE_PENDING_INPUT_LINKS_AND_BUNDLE_ADMISSION","source_process",pin(source.ledger(),67108864,cancellation),"export_process",pin(exported.ledger(),67108864,cancellation),"results_admitted",false,"whole_goal_complete",false));
        return new Result(captures,prepared,audit);
    }

    /** Literal argv planning: original source, every reference track, complete matrix/model and explicit source-supported cache override. */
    static Plan plan(String work,String source,String science,String engine,String manager,String containers,String image,String reference,String assembly,boolean annotations,long maximumRows)throws IOException {
        for(String path:List.of(work,source,science,engine,manager)){shellPath(path);}
        for(String path:List.of(containers,image,reference)){CaddPredictionRequest.path(path.toString());if(path.toString().contains(":")||path.toString().contains(","))throw new IOException("Literal original container bind syntax cannot represent a colon or comma in this external path");}
        if(maximumRows<1||maximumRows>1000000000L)throw new IOException("Explicit complete source-row capacity required");
        var environment=new LinkedHashMap<String,String>();environment.put("PATH","/usr/bin:/bin");environment.put("LC_ALL","C");environment.put("LANG","C");environment.put("TZ","UTC");environment.put("APPTAINER_CACHEDIR",child(work,"apptainer-cache").toString());environment.put("APPTAINER_TMPDIR",child(work,"apptainer-tmp").toString());
        var inside=new LinkedHashMap<String,String>();inside.put("PATH",child(work,"bin")+":"+child(engine,"bin")+":"+child(manager,"bin")+":/usr/bin:/bin");inside.put("TMPDIR","/tmp");inside.put("XDG_CACHE_HOME",child(work,"cache").toString());inside.put("CADD",source.toString());inside.put("PYTHONDONTWRITEBYTECODE","1");inside.put("PYTHONNOUSERSITE","1");inside.put("CONDA_NO_PLUGINS","true");inside.put("CONDA_SOLVER","classic");inside.put("CONDA_OFFLINE","true");inside.put("CONDA_PKGS_DIRS",child(work,"conda-packages").toString());inside.put("CONDA_ENVS_PATH",child(source,"envs/conda").toString());inside.put("CONDARC",child(work,"home/.condarc").toString());inside.put("OMICS_CADD_CONDA_GUARD",child(work,"analysis-guard.json").toString());inside.put("LC_ALL","C");inside.put("LANG","C");inside.put("TZ","UTC");
        var prefix=new ArrayList<>(List.of(child(containers,"bin/apptainer").toString(),"exec","--userns","--pid","--containall","--no-home","--cleanenv","--no-mount","cwd,home,hostfs,bind-paths,tmp","--pwd",work.toString()));
        for(String external:List.of(source,engine,manager))bind(prefix,external,external,"ro");
        bind(prefix,reference,child(source,"data/annotations/"+assembly+"_v1.6"),"ro");bind(prefix,work,work,"rw");bind(prefix,child(work,"home"),"/root","rw");bind(prefix,child(work,"tmp"),"/tmp","rw");
        for(var item:inside.entrySet()){prefix.add("--env");prefix.add(item.getKey()+"="+item.getValue());}prefix.add(image.toString());
        var command=new ArrayList<>(prefix);command.addAll(List.of(child(engine,"bin/python").toString(),"-B","-m","snakemake",child(work,"whole.tsv.gz").toString(),"--cores","1","--configfile",child(source,text(CaddPredictionProfiles.configuration(assembly,annotations).get("path"))).toString(),"--snakefile",child(source,"Snakefile").toString(),"--sdm","conda","--conda-prefix",child(source,"envs/conda").toString(),"--notemp","--keep-incomplete","--printshellcmds","--config","PrescoredFolder=data/omicsmatic_predict_all_absent"));
        var args=List.of("python","-B",child(work,"export_scoring_evidence.py").toString(),"--imputed",child(work,"whole.csv.gz").toString(),"--model",child(source,text(CaddPredictionProfiles.assembly(assembly).get("model_path"))).toString(),"--assembly",assembly,"--maximum-rows",Long.toString(maximumRows),"--out",child(work,"export").toString());
        var shell=new StringBuilder("set -euo pipefail; source ").append(quote(child(manager,"bin/activate").toString())).append(' ').append(quote(science.toString())).append("; export OMP_NUM_THREADS=1 GOTO_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1; ");
        for(String arg:args)shell.append(quote(arg)).append(' ');
        var export=new ArrayList<>(prefix);export.addAll(List.of("/bin/bash","-c",shell.toString()));return new Plan(command,export,environment);
    }
    private static void bind(List<String> args,String from,String to,String mode){args.add("-B");args.add(from+":"+to+":"+mode);}
    private static String child(String parent,String member){return parent+"/"+member;}
    private static void shellPath(String path)throws IOException {CaddPredictionRequest.path(path);if(!path.matches("[A-Za-z0-9_./+-]+"))throw new NextflowProcess.Unavailable("Original CADD unquoted shell paths require a separately prepared plain ASCII execution/runtime prefix; dependent analysis skipped. Original input paths and biological identifiers are retained.");}
    private static String quote(String value){return "'"+value.replace("'","'\"'\"'")+"'";}
    private static boolean gzip(Path file)throws IOException {try(var in=Files.newInputStream(file)){return in.read()==31&&in.read()==139;}}
    static Pin copy(Path source,Path target,long maximum,Runnable cancellation)throws IOException {
        Pin before=pin(source,maximum,cancellation);long count=0;byte[] buffer=new byte[65536];
        try(var in=Files.newInputStream(source,LinkOption.NOFOLLOW_LINKS);var out=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){
            for(int n;(n=in.read(buffer))!=-1;){cancellation.run();if(n>before.bytes()-count)throw new IOException("Original full capture grew while copying: "+source);out.write(buffer,0,n);count+=n;}
        }
        if(count!=before.bytes()||!before.equals(pin(source,maximum,cancellation))||!before.equals(pin(target,maximum,cancellation)))throw new IOException("A complete original capture changed during copying: "+source);return before;
    }
    private static void capture(Path work,Path source,Path captures,CaddPredictionRequest.Request request,Runnable cancellation)throws IOException {
        var paths=new LinkedHashMap<String,Path>();paths.put("source-prepared.vcf",work.resolve("whole.novel.vcf"));paths.put("annotation.tsv.gz",work.resolve("whole.anno.tsv.gz"));paths.put("imputed.csv.gz",work.resolve("whole.csv.gz"));paths.put("novel.tsv",work.resolve("whole.novel.tsv"));paths.put("final.tsv.gz",work.resolve("whole.tsv.gz"));paths.put("prescored.tsv",work.resolve("whole.pre.tsv"));paths.put("conversion.txt",source.resolve(text(CaddPredictionProfiles.assembly(request.assembly()).get("conversion_path"))));
        var origins=new TreeMap<String,Object>();for(var item:paths.entrySet())origins.put(item.getKey(),Map.of("path",item.getValue().toString(),"pin",copy(item.getValue(),captures.resolve(item.getKey()),request.fileBytes(),cancellation)));
        Path export=directory(work.resolve("export"));Files.createDirectory(captures.resolve("export"));
        try(var stream=Files.list(export)){for(var iterator=stream.iterator();iterator.hasNext();){Path file=iterator.next();String name=member(file.getFileName().toString());origins.put("export/"+name,Map.of("path",file.toString(),"pin",copy(file,captures.resolve("export").resolve(name),request.fileBytes(),cancellation)));}}
        writeJson(captures.resolve("SOURCE-ORIGINS.json"),origins);
    }
    static Map<String,Object> statistics(CaddPredictionInput.Statistics s){
        var p=new LinkedHashMap<String,Object>();p.put("physical_lines",s.physicalLines());p.put("data_rows",s.dataRows());p.put("header_lines",s.headerLines());p.put("metadata_lines",s.metadataLines());p.put("malformed_source_omitted_rows",s.malformedSourceOmittedRows());p.put("alternate_alleles",s.alternateAlleles());p.put("eligible_alleles",s.eligibleAlleles());p.put("source_omitted_alleles",s.sourceOmittedAlleles());p.put("rows_with_trailing_fields",s.rowsWithTrailingFields());p.put("rows_with_genotype_columns",s.rowsWithGenotypeColumns());p.put("generated_headers",s.generatedHeaders());p.put("prepared_unique_rows",s.preparedUniqueRows());p.put("collapsed_duplicate_rows",s.collapsedDuplicateRows());p.put("decoded_characters",s.decodedCharacters());return p;
    }
}
