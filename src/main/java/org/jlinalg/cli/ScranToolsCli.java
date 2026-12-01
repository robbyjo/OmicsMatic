/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole-input unchanged scran source operations with native result checks. */
public final class ScranToolsCli {
    private ScranToolsCli() { }
    static final String KIND="COMPLETE_ORIGINAL_SCRAN_WORKFLOW";
    static final List<String> ASSETS=List.of("LOCK.json","SOURCE.json","dependencies-explicit.txt","LICENSE-GPL-3.0.txt","LICENSE-MIT-DEPENDENCIES.txt","scran_1.28.2.tar.gz","scran_1.30.2.tar.gz","scran_1.34.0.tar.gz","sparseMatrixStats_1.18.0.tar.gz","DelayedMatrixStats_1.28.1.tar.gz","prepare_runtime.py","bind_runtime.py","probe.R","original_guard.R","native_export.R","workflow.R","SETUP.md","request-example.json");
    static final String ACTION="Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, bundle/source/diagnostics.json and bundle/process/process.stderr. Missing, forbidden or unqualified prerequisites: SKIP3/exit3; skip dependent analysis and separately provide the permitted Linux x86_64 runtime. Keep local WSL disabled. Invalid data, integrity, process, capacity or numerical failure: FAIL2/exit2; no completed operation or result prefix is admitted. Diagnose before a NEW output. No source patches, input/identifier/nonfinite repairs, automatic design inference, input subsets, silent option/version changes or saved-binding refreshes. Retain original inputs and the actual producing JAR. Setup, saved verification and analysis are separate; analysis never installs or downloads packages.";
    static final String WARNING="Original scran workflow integration under qualification. VARIANCE_HVG runs modelGeneVar and getTopHVGs on the full declared assay, with explicit optional block or numeric design columns. SNN_GRAPH uses the full named reduction directly. MARKERS runs original findMarkers with explicit group labels and optional block/design. Defaults and declared scientific options remain with the original source. The complete trusted SingleCellExperiment RDS and complete raw original result are retained. Only dense/dgCMatrix assays and in-memory reductions are supported; external HDF5-backed payloads require separate complete-input capture. Normalization, PCA, Louvain/modularity, AUC scoring and manual cluster merges are separate operations.\n\nSeparate original1.28.2,1.30.2 and1.34.0 profiles are supplied on a pinned R4.4.3 dependency environment; select the exact requested edition. These are not historical author runtimes, and versions are never substituted. P082's author model matrix and literal effect-threshold notation remain unresolved. A supplied design selects the source linear-model branch rather than default Welch, and the source adds group terms itself. No author design, cluster labels, normalization or biological decision is inferred. Source numeric missing values remain missing and are counted; they do not mean biological absence. Nonmissing infinities and numerical/convergence warnings prevent complete admission.\n\nJava checks complete exported feature/cell/group coverage, original numeric payload shape/range, available variance identities, every HVG index against native selection and the complete graph endpoints/weights. It does not independently reconstruct trend fitting, marker fits, neighbour search or raw RDS decoding. Original raw results and full source namespace checks are retained. Saved verification requires the identical producing JAR and runs no R; capture hashes do not authenticate execution history. No whole-paper, author-environment, biological or whole-goal completion is claimed.\n\n"+ACTION;
    static final String HELP="""
        java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --request REQUEST.json --out NEW_DIRECTORY
        java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
        java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --export-setup NEW_DIRECTORY

        Original scran1.28.2/1.30.2/1.34.0: variance/HVG, SNN graph, or markers.
        Whole trusted SCE input, explicit group/block/design and scientific options.
        Integration under qualification; no whole scran family credit yet.
        Missing prerequisites SKIP3/exit3; invalid/numerical/integrity FAIL2/exit2.
        Read WARNINGS.md and exported SETUP.md; retain the actual producing JAR.
        """;
    public static void main(String[] args) {System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("scran interrupted; no complete result");};
        try {
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")) {
                owned=ScranRequest.path(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;
                var rows=new TreeMap<String,Pin>();for(String name:ASSETS){Files.write(owned.resolve(name),ScranRuntime.resource(name),StandardOpenOption.CREATE_NEW);rows.put(name,ScranRuntime.asset(name));}
                writeJson(owned.resolve("SETUP-MANIFEST.json"),Map.of("files",rows,"installation_performed",false,"analysis_performed",false));Files.writeString(owned.resolve("WARNINGS.md"),WARNING,StandardOpenOption.CREATE_NEW);out.println("Exported separate scran setup: "+owned);return 0;
            }
            if(args.length!=4||!Set.of("--request","--verify").contains(args[0])||!args[2].equals(args[0].equals("--request")?"--out":"--scratch"))throw new IOException("Require --request JSON --out NEW, --verify BUNDLE --scratch NEW, --export-setup NEW or --help");
            Path input=ScranRequest.path(args[1]);owned=ScranRequest.path(args[3]);directory(owned.getParent());HicProIo.disjoint(input,owned);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# scran warnings and required actions\n\n"+WARNING,StandardOpenOption.CREATE_NEW);
            if(args[0].equals("--verify"))verify(input,owned,check);else execute(input,owned,check);
            out.println("Completed scoped scran "+(args[0].equals("--verify")?"saved verification":"operation")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        } catch(Exception|LinkageError|OutOfMemoryError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_SCRAN_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_SCRAN_RESULT";
            err.println(status+": "+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try {writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",failure.toString(),"required_action",ACTION));Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+failure+'\n',StandardOpenOption.CREATE,StandardOpenOption.APPEND);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));}catch(IOException diagnostic){err.println("Could not save original scran failure: "+diagnostic);}
            return code;
        }
    }
    static Pin producer(Runnable check)throws IOException {
        try {Path path=Path.of(ScranToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the packaged producing JAR for original scran execution/verification");return pin(path,1_000_000_000L,check);}catch(java.net.URISyntaxException failure){throw new IOException("Producing scran JAR unavailable",failure);}
    }
    static void execute(Path input,Path owned,Runnable check)throws Exception {
        Path bundle=Files.createDirectory(owned.resolve("bundle"));Pin requestPin=pin(input,4_194_304,check);Files.copy(input,bundle.resolve("request.json"));var request=ScranRequest.read(bundle.resolve("request.json"));
        ScranRuntime.platform();Pin producing=producer(check);var runtime=ScranRuntime.open(ScranRequest.path(request.get("runtime_binding")),text(request.get("edition")),check);HicProIo.disjoint(runtime.home(),owned);
        var protectedFiles=new LinkedHashMap<Path,Pin>();protectedFiles.put(input,requestPin);protectedFiles.put(bundle.resolve("request.json"),requestPin);
        Path original=ScranRequest.path(request.get("input_sce_rds"));HicProIo.disjoint(original,owned);if(!Files.isRegularFile(original,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing complete trusted input SCE RDS; supply the original whole input or skip dependent analysis");
        Path copied=Files.createDirectory(bundle.resolve("inputs")).resolve("input-sce.rds");long cap=ScranRequest.limits(request).fileBytes();Pin before=pin(original,cap,check);Files.copy(original,copied);
        if(!pin(original,cap,check).equals(before)||!pin(copied,cap,check).equals(before))throw new IOException("Original scran input changed during capture");protectedFiles.put(original,before);protectedFiles.put(copied,before);
        Files.copy(bundle.resolve("request.json"),bundle.resolve("effective-request.json"));for(String name:ASSETS)Files.write(bundle.resolve(name),ScranRuntime.resource(name),StandardOpenOption.CREATE_NEW);
        Files.copy(runtime.file(),bundle.resolve("runtime-binding.json"));Files.copy(runtime.file().getParent().resolve("probe.json"),bundle.resolve("runtime-probe.json"));
        Path work=Files.createDirectory(owned.resolve("workspace"));
        var environment=Map.ofEntries(Map.entry("PATH",runtime.rscript().getParent()+":/usr/bin:/bin"),Map.entry("LC_ALL","C.UTF-8"),Map.entry("LANG","C.UTF-8"),Map.entry("TZ","UTC"),Map.entry("R_ENVIRON_USER","/dev/null"),Map.entry("R_PROFILE_USER","/dev/null"),Map.entry("OMP_NUM_THREADS","1"),Map.entry("OPENBLAS_NUM_THREADS","1"),Map.entry("MKL_NUM_THREADS","1"),Map.entry("TMPDIR",work.toString()));
        var command=List.of(runtime.rscript().toString(),"--vanilla",bundle.resolve("workflow.R").toString(),bundle.toString());writeJson(bundle.resolve("source-command.json"),Map.of("argv",command,"environment",environment,"cwd",work.toString(),"owned",owned.toString()));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);for(var e:protectedFiles.entrySet())if(!pin(e.getKey(),Math.max(cap,4_194_304),check).equals(e.getValue()))throw new IOException("Protected whole scran input changed "+e.getKey());};
        NextflowProcess.executeSessionEnvironment(command,environment,bundle.resolve("process"),work,owned,ScranRequest.limits(request),integrity,check);
        sourceScope(bundle,request);var audit=ScranAudit.run(bundle,request,check);writeJson(bundle.resolve("native-audit.json"),audit);integrity.verify();
        Files.writeString(owned.resolve("WARNINGS.md"),"\n\nOriginal missing numeric result values retained: "+audit.get("original_missing_numeric_values_retained")+". Missing values are not biological absence.\n",StandardOpenOption.APPEND);Files.copy(owned.resolve("WARNINGS.md"),bundle.resolve("WARNINGS.md"));
        writeJson(bundle.resolve("producer.json"),Map.of("identity",producing,"retain_actual_producing_jar",true));if(!producer(check).equals(producing))throw new IOException("Actual producing scran JAR changed");
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"files",ScDblFinderToolsCli.inventory(bundle,check),"producer",producing,"hashes_authenticate_execution_history",false));
        verify(bundle,Files.createDirectory(owned.resolve("post-capture-verification")),check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_SCRAN_OPERATION","operation",request.get("operation"),"edition",request.get("edition"),"producer",producing,"whole_goal_complete",false));
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);if(Files.exists(bundle.resolve("SOURCE-FAILURE.json")))throw new IOException("Original scran source failure prevents admission");
        Path file=bundle.resolve("capture-files.json");Pin identity=pin(file,67_108_864,check);var seal=object(json(file,67_108_864));keys(seal,"kind","files","producer","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000L)))throw new IOException("Require identical producing JAR and complete original scran capture");
        var before=ScDblFinderToolsCli.inventory(bundle,check);HicProBundle.same(seal.get("files"),before,"Complete scran capture differs");
        var request=ScranRequest.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"Original/effective scran requests differ");
        for(String name:ASSETS)if(!pin(bundle.resolve(name),8_388_608,check).equals(ScranRuntime.asset(name)))throw new IOException("Captured scran asset changed "+name);
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));ScranRuntime.verifyDeclaration(binding,text(request.get("edition")));
        if(!pin(bundle.resolve("runtime-probe.json"),4_194_304,check).equals(fingerprint(binding.get("probe"),4_194_304)))throw new IOException("Captured original scran import probe differs");
        var invocation=object(json(bundle.resolve("source-command.json"),4_194_304));keys(invocation,"argv","environment","cwd","owned");var argv=strings(invocation.get("argv"));String owned=text(invocation.get("owned"));
        if(argv.size()!=4||!argv.get(0).equals(binding.get("rscript"))||!argv.get(1).equals("--vanilla")||!argv.get(2).equals(argv.get(3)+"/workflow.R")||!argv.get(3).equals(owned+"/bundle")||!invocation.get("cwd").equals(owned+"/workspace"))throw new IOException("Original scran invocation/roots differ");
        HicProBundle.checkProcess(bundle.resolve("process"),argv,text(invocation.get("cwd")),owned,ScranRequest.limits(request));sourceScope(bundle,request);
        var audit=ScranAudit.run(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-audit.json"),67_108_864),audit,"Recomputed complete scran native audit differs");writeJson(scratch.resolve("native-audit.json"),audit);
        HicProBundle.same(before,ScDblFinderToolsCli.inventory(bundle,check),"Original scran capture changed during verification");if(!pin(file,67_108_864,check).equals(identity))throw new IOException("Original scran capture seal changed");
        writeJson(scratch.resolve("COMPLETED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_SCRAN_VERIFICATION","source_reexecuted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
    static void sourceScope(Path bundle,Map<?,?> request)throws IOException {
        for(String name:List.of("inputs/input-sce.rds","source/raw-original-result.rds","source/diagnostics.json","source/effective-arguments.json"))if(!Files.isRegularFile(bundle.resolve(name),LinkOption.NOFOLLOW_LINKS)||Files.size(bundle.resolve(name))==0)throw new IOException("Missing full original scran result "+name);
        var complete=object(json(bundle.resolve("source/COMPLETED.json"),4_194_304));
        if(!"PASS_COMPLETE_ORIGINAL_SCRAN_OPERATION".equals(complete.get("status"))||!request.get("edition").equals(complete.get("edition"))||!request.get("operation").equals(complete.get("operation"))||integer(complete.get("original_namespace_functions"),239,239)!=239||!Boolean.TRUE.equals(complete.get("source_namespace_unchanged"))||!Boolean.TRUE.equals(complete.get("all_original_input_cells_and_features_retained"))||!Boolean.TRUE.equals(complete.get("complete_original_result_retained")))throw new IOException("Original whole-input scran scope incomplete");
        for(String name:List.of("source/original-namespace.json","source/namespace-after/original-namespace.json")) {
            var guard=object(json(bundle.resolve(name),4_194_304));if(!request.get("edition").equals(guard.get("edition"))||integer(guard.get("function_count"),239,239)!=239||!Boolean.TRUE.equals(guard.get("all_original_definitions_match"))||!Boolean.TRUE.equals(guard.get("installed_owned_function_population_matches"))||!Boolean.FALSE.equals(guard.get("original_namespace_modified"))||list(guard.get("functions")).size()!=239)throw new IOException("Original scran namespace comparison incomplete");
            for(Object value:list(guard.get("functions")))if(!Boolean.TRUE.equals(object(value).get("matches_original")))throw new IOException("Original scran definition differs");
        }
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));String home=text(binding.get("runtime_home"))+"/";var files=object(binding.get("runtime_files"));var host=object(binding.get("host_files"));
        for(var e:object(json(bundle.resolve("source/actual-mapped-files.json"),67_108_864)).entrySet()) {
            String name=text(e.getKey());Object row=name.startsWith(home)?files.get(name.substring(home.length())):host.get(name);
            if(row==null||!fingerprint(e.getValue(),2_000_000_000L).equals(fingerprint(row,2_000_000_000L)))throw new IOException("Original scran mapped an unbound/changed runtime file: "+name);
        }
    }
}
