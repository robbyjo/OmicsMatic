/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Unchanged original whole-input doublet detection and portable numerical checks. */
public final class ScDblFinderToolsCli {
    private ScDblFinderToolsCli() { }
    static final String KIND="COMPLETE_ORIGINAL_SCDBLFINDER_DOUBLETS_WORKFLOW";
    static final List<String> ASSETS=List.of("LOCK.json","SOURCE.json","bind_runtime.py","probe.R","original_guard.R","native_export.R","workflow.R","prepare_runtime.py","SETUP.md","request-example.json","scDblFinder-4088b789d305eb2fd43b6f64e6d4b573834a95ea.tar.gz","dependencies-explicit.txt","LICENSE-GPL-3.0.txt");
    static final String ACTION="Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, bundle/source/diagnostics.json, effective-arguments.json and bundle/process/process.stderr. Missing, forbidden or unqualified prerequisites: SKIP3/exit3; skip dependent analysis and export setup. Invalid data, capacity, nonfinite output, original numerical/convergence warnings or changed input/source/runtime: FAIL2/exit2; no complete requested result. Preserve every whole input, original raw/partial/failed result, runtime and actual producing JAR. Diagnose before a NEW output; no upstream patches, external input subsets, identifier/nonfinite repairs, silent setting changes or saved-identity refreshes.";
    static final String WARNING="Unchanged scDblFinder1.23.4 performs RNA doublet detection with original xgboost/default processing and original split-by-sample behavior. The complete trusted local SingleCellExperiment RDS, original full result table, all observed and artificial rows, thresholds and warnings are retained. This adapter fixes only returnType=table to retain the complete original result; requested scientific options pass to the original function. RDS must be trusted. Supply explicit original sample/cluster columns or deliberately request no columns/automatic clusters. No ambient-RNA correction, normalization, annotation or biological cluster decisions outside the original method are inferred. Cell Ranger remains excluded.\n\nJava checks all exported finite scores, strict score>threshold original class relationships, whole observed-cell identity/coverage, original observed/artificial diagnostics, sample-size-weighted rate summaries and available cluster-pair expectations. Diagnostic FNR/FDR/FPR use score>=threshold and compare observed cells with artificial doublets; they are not biological error-rate estimates. Optional KEEP_BELOW and EXCLUDE_ABOVE criteria are separate explicit masks and do not replace original classes or remove rows. The global weighted rate and pair summaries do not reconstruct the original threshold optimizer. No independent classifier training/forest reconstruction or raw-RDS decoding is claimed. The original package does not return its fitted XGBoost forests in this result.\n\nOnly one reviewed paper reports1.23.4; other versions, full calls and sample assignments remain unreported. No whole paper, Cell Ranger/CellBender stage, SCTransform/Harmony stage or author dataset is reproduced. This runtime has R4.4.3 and exact dependencies; it does not establish the author's historical runtime. The complete private payload, host libraries and all81 original ordinary/S4 definitions are checked before and after execution. Saved verification needs the identical actual producing JAR and performs no R execution; capture hashes do not authenticate execution history.\n\n"+ACTION;
    static final String HELP="""
        scdblfinder-tools --request REQUEST.json --out NEW_DIRECTORY
        scdblfinder-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
        scdblfinder-tools --export-setup NEW_DIRECTORY

        Unchanged scDblFinder1.23.4 RNA doublet detection from a whole trusted SCE RDS.
        Explicit sample/cluster choices; original xgb/default/split classifier.
        Full original result plus observed-cell CSV and optional declared score mask.
        Linux x86_64 execution; Windows/Linux saved native verification.
        Missing prerequisite SKIP3/exit3; invalid/numerical/integrity FAIL2/exit2.
        Retain the actual producing JAR, whole inputs and all failed/partial outputs.
        See docs/scdblfinder-tools.md and exported SETUP.md/request-example.json.
        """;
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("ScDblFinder interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")){
                owned=ScDblFinderRequest.path(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;
                for(String n:ASSETS)Files.write(owned.resolve(n),ScDblFinderRuntime.resource(n),StandardOpenOption.CREATE_NEW);
                var rows=new TreeMap<String,Pin>();for(String n:ASSETS)rows.put(n,ScDblFinderRuntime.asset(n));writeJson(owned.resolve("SETUP-MANIFEST.json"),Map.of("files",rows,"installation_or_analysis_performed",false));Files.writeString(owned.resolve("WARNINGS.md"),"# ScDblFinder setup export only\n\n"+WARNING,StandardOpenOption.CREATE_NEW);out.println("Exported ScDblFinder setup: "+owned);return 0;
            }
            if(args.length!=4||!Set.of("--request","--verify").contains(args[0])||!args[2].equals(args[0].equals("--request")?"--out":"--scratch"))throw new IOException("Require --request JSON --out NEW, --verify BUNDLE --scratch NEW, --export-setup NEW or --help");
            Path input=ScDblFinderRequest.path(args[1]);owned=ScDblFinderRequest.path(args[3]);directory(owned.getParent());HicProIo.disjoint(input,owned);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# ScDblFinder warnings and required actions\n\n"+WARNING+'\n',StandardOpenOption.CREATE_NEW);
            if(args[0].equals("--verify")){verify(input,owned,check);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_SCDBLFINDER_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}else execute(input,owned,check);
            out.println("Completed scoped ScDblFinder "+(args[0].equals("--verify")?"native verification":"workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(Exception|LinkageError|OutOfMemoryError e){
            int code=e instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_SCDBLFINDER_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_SCDBLFINDER_RESULT";err.println(status+": "+e+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",e.toString(),"required_action",ACTION));if(!Files.exists(owned.resolve("WARNINGS.md")))Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\n"+e+"\n\n"+WARNING,StandardOpenOption.CREATE_NEW);else Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+e+'\n',StandardOpenOption.APPEND);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));}catch(IOException diagnostic){err.println("Could not save ScDblFinder failure diagnostics: "+diagnostic);}return code;
        }
    }
    static Pin producer(Runnable check)throws IOException {
        try{Path p=Path.of(ScDblFinderToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the packaged producing JAR for original ScDblFinder execution/verification");return pin(p,1_000_000_000L,check);}catch(java.net.URISyntaxException e){throw new IOException("Producing ScDblFinder JAR unavailable",e);}
    }
    static void execute(Path input,Path owned,Runnable check)throws Exception {
        Pin producing=producer(check);Path bundle=Files.createDirectory(owned.resolve("bundle"));Pin originalRequest=pin(input,4_194_304,check);Files.copy(input,bundle.resolve("request.json"));var request=ScDblFinderRequest.read(bundle.resolve("request.json"));
        ScDblFinderRuntime.requireExecutionPlatform();
        var runtime=ScDblFinderRuntime.open(ScDblFinderRequest.path(request.get("runtime_binding")),text(request.get("edition")),check);HicProIo.disjoint(runtime.home(),owned);
        var protectedFiles=new LinkedHashMap<Path,Pin>();protectedFiles.put(input,originalRequest);protectedFiles.put(bundle.resolve("request.json"),originalRequest);Files.createDirectory(bundle.resolve("inputs"));
        Path source=ScDblFinderRequest.path(request.get("input_sce_rds"));HicProIo.disjoint(source,owned);if(!Files.exists(source,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing complete trusted SingleCellExperiment RDS; provide the original input or skip dependent analysis");Path target=bundle.resolve("inputs/input-sce.rds");long cap=ScDblFinderRequest.limits(request).fileBytes();Pin before=pin(source,cap,check);Files.copy(source,target);
        if(!pin(target,cap,check).equals(before)||!pin(source,cap,check).equals(before))throw new IOException("Complete ScDblFinder input changed during capture");protectedFiles.put(source,before);protectedFiles.put(target,before);
        Files.copy(bundle.resolve("request.json"),bundle.resolve("effective-request.json"));for(String n:ASSETS)Files.write(bundle.resolve(n),ScDblFinderRuntime.resource(n),StandardOpenOption.CREATE_NEW);
        Files.copy(runtime.file(),bundle.resolve("runtime-binding.json"));Files.copy(runtime.file().getParent().resolve("probe.json"),bundle.resolve("runtime-probe.json"));
        Path work=Files.createDirectory(owned.resolve("workspace"));
        var environment=Map.ofEntries(Map.entry("PATH",runtime.rscript().getParent()+":/usr/bin:/bin"),Map.entry("LC_ALL","C.UTF-8"),Map.entry("LANG","C.UTF-8"),Map.entry("TZ","UTC"),Map.entry("R_ENVIRON_USER","/dev/null"),Map.entry("R_PROFILE_USER","/dev/null"),Map.entry("OMP_NUM_THREADS","1"),Map.entry("OPENBLAS_NUM_THREADS","1"),Map.entry("MKL_NUM_THREADS","1"),Map.entry("TMPDIR",work.toString()));
        var command=List.of(runtime.rscript().toString(),"--vanilla",bundle.resolve("workflow.R").toString(),bundle.toString());writeJson(bundle.resolve("source-command.json"),Map.of("argv",command,"environment",environment,"cwd",work.toString(),"owned",owned.toString()));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);for(var e:protectedFiles.entrySet())if(!pin(e.getKey(),Math.max(cap,4_194_304),check).equals(e.getValue()))throw new IOException("Protected original ScDblFinder input changed "+e.getKey());};
        NextflowProcess.executeSessionEnvironment(command,environment,bundle.resolve("process"),work,owned,ScDblFinderRequest.limits(request),integrity,check);
        sourceScope(bundle,request);var audit=ScDblFinderAudit.run(bundle,request,check);writeJson(bundle.resolve("native-audit.json"),audit.summary());ScDblFinderAudit.writeCells(bundle.resolve("cell-results.csv"),audit);integrity.verify();
        Files.copy(owned.resolve("WARNINGS.md"),bundle.resolve("WARNINGS.md"));writeJson(bundle.resolve("producer.json"),Map.of("identity",producing,"retain_actual_producing_jar",true));if(!producer(check).equals(producing))throw new IOException("Actual producing ScDblFinder JAR changed");
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"files",inventory(bundle,check),"producer",producing,"hashes_authenticate_execution_history",false));
        Path post=Files.createDirectory(owned.resolve("post-capture-verification"));verify(bundle,post,check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_SCDBLFINDER_DOUBLETS_WORKFLOW","operation",request.get("operation"),"edition",request.get("edition"),"producer",producing,"whole_goal_complete",false));
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);if(Files.exists(bundle.resolve("SOURCE-FAILURE.json")))throw new IOException("Original ScDblFinder source failure prevents bundle admission");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","files","producer","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000L)))throw new IOException("Require identical retained producing JAR and complete ScDblFinder capture");
        var before=inventory(bundle,check);HicProBundle.same(seal.get("files"),before,"Entire original ScDblFinder capture differs");
        var request=ScDblFinderRequest.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"ScDblFinder original/effective request differs");
        for(String n:ASSETS)if(!pin(bundle.resolve(n),8_388_608,check).equals(ScDblFinderRuntime.asset(n)))throw new IOException("Saved original ScDblFinder workflow asset differs "+n);
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));ScDblFinderRuntime.verifyDeclaration(binding,text(request.get("edition")));if(!pin(bundle.resolve("runtime-probe.json"),4_194_304,check).equals(fingerprint(binding.get("probe"),4_194_304)))throw new IOException("Saved original ScDblFinder import evidence differs");
        var invocation=object(json(bundle.resolve("source-command.json"),4_194_304));keys(invocation,"argv","environment","cwd","owned");var command=strings(invocation.get("argv"));
        if(command.size()!=4||!command.get(0).equals(binding.get("rscript"))||!command.get(1).equals("--vanilla")||!command.get(2).equals(command.get(3)+"/workflow.R"))throw new IOException("Original ScDblFinder invocation differs");
        String owned=text(invocation.get("owned"));if(!command.get(3).equals(owned+"/bundle")||!invocation.get("cwd").equals(owned+"/workspace"))throw new IOException("Original ScDblFinder execution roots differ");
        HicProBundle.checkProcess(bundle.resolve("process"),command,text(invocation.get("cwd")),owned,ScDblFinderRequest.limits(request));
        sourceScope(bundle,request);var audit=ScDblFinderAudit.run(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-audit.json"),67_108_864),audit.summary(),"Recomputed complete native ScDblFinder audit differs");writeJson(scratch.resolve("native-audit.json"),audit.summary());ScDblFinderAudit.writeCells(scratch.resolve("cell-results.csv"),audit);if(!pin(bundle.resolve("cell-results.csv"),1_000_000_000L,check).equals(pin(scratch.resolve("cell-results.csv"),1_000_000_000L,check)))throw new IOException("Recomputed complete source-cell CSV differs");
        HicProBundle.same(before,inventory(bundle,check),"Original ScDblFinder capture changed during verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("ScDblFinder capture seal changed during verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_SCDBLFINDER_VERIFICATION","source_reexecuted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
    static void sourceScope(Path bundle,Map<?,?> request)throws IOException {
        for(String name:List.of("inputs/input-sce.rds","source/raw-original-result.rds","source/raw-original-metadata.rds","source/raw-original-result.tsv","source/diagnostics.json","source/effective-arguments.json"))if(!Files.isRegularFile(bundle.resolve(name),LinkOption.NOFOLLOW_LINKS)||Files.size(bundle.resolve(name))==0)throw new IOException("Complete retained original scDblFinder evidence missing: "+name);
        var c=object(json(bundle.resolve("source/COMPLETED.json"),4_194_304));
        if(!"PASS_COMPLETE_ORIGINAL_SCDBLFINDER_DOUBLETS".equals(c.get("status"))||!request.get("edition").equals(c.get("edition"))||integer(c.get("original_namespace_functions"),81,81)!=81||!Boolean.TRUE.equals(c.get("source_namespace_unchanged"))||!Boolean.TRUE.equals(c.get("all_original_input_cells_retained"))||!Boolean.TRUE.equals(c.get("complete_original_result_retained"))||!Boolean.TRUE.equals(c.get("all_scores_finite")))throw new IOException("Original scDblFinder did not complete the exact whole-input operation");
        for(String n:List.of("source/original-namespace.json","source/namespace-after/original-namespace.json")){
            var g=object(json(bundle.resolve(n),4_194_304));if(integer(g.get("function_count"),81,81)!=81||!Boolean.TRUE.equals(g.get("all_original_definitions_match"))||!Boolean.TRUE.equals(g.get("installed_owned_function_population_matches"))||!Boolean.FALSE.equals(g.get("original_namespace_modified"))||list(g.get("functions")).size()!=81)throw new IOException("Complete original namespace comparison unavailable");
            for(Object v:list(g.get("functions")))if(!Boolean.TRUE.equals(object(v).get("matches_original")))throw new IOException("An original scDblFinder definition differs");
        }
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));String home=text(binding.get("runtime_home"))+"/";var runtimeFiles=object(binding.get("runtime_files"));var hostFiles=object(binding.get("host_files"));
        for(var e:object(json(bundle.resolve("source/actual-mapped-files.json"),67_108_864)).entrySet()){
            String name=text(e.getKey());Object row=name.startsWith(home)?runtimeFiles.get(name.substring(home.length())):hostFiles.get(name);
            if(row==null||!fingerprint(e.getValue(),2_000_000_000L).equals(fingerprint(row,2_000_000_000L)))throw new IOException("Original analysis mapped an unbound or changed runtime/host file: "+name+"; retain this attempt and diagnose before a NEW binding");
        }
    }
    static Map<String,Object> inventory(Path bundle,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0;int count=0;
        try(var walk=Files.walk(bundle)){var it=walk.iterator();while(it.hasNext()){
            check.run();Path p=it.next();if(++count>100_000)throw new IOException("ScDblFinder evidence population capacity");if(Files.isSymbolicLink(p))throw new IOException("ScDblFinder evidence links are forbidden");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;
            String name=member(bundle.relativize(p).toString().replace('\\','/'));if(name.equals("capture-files.json"))continue;Pin identity=pin(p,2_000_000_000L,check);total=Math.addExact(total,identity.bytes());if(total>100_000_000_000L)throw new IOException("Complete ScDblFinder evidence byte capacity");rows.put(name,identity);
        }}return rows;
    }
}
