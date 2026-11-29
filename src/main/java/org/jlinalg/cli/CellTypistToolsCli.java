/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original CPU caller and portable native result verification. */
public final class CellTypistToolsCli {
    private CellTypistToolsCli(){ }
    static final String KIND="PRIVATE_COMPLETE_ORIGINAL_CELLTYPIST_CPU_WORKFLOW";
    static final String ACTION="Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, bundle/source/*-warnings.json and bundle/process/process.stderr. Missing/forbidden exact prerequisites: SKIP3/exit3; skip dependent analysis, export setup, and prepare a permitted exact runtime separately. Invalid data, numerical/convergence warnings, changed source/input/runtime, unavailable requested voting or capacity failure: FAIL2/exit2; no complete requested result. Preserve original whole inputs, model, partial outputs and producing JAR. Diagnose before using a NEW output. Never patch source, subset cells/genes, repair IDs/NaN or refresh saved identities to pass.";
    static final String WARNING="Original unmodified CellTypist1.6.0/1.6.3 CPU training (including original two-pass feature selection), annotation, over-clustering, dotplot and H5AD export. Native Java checks every exported query cell, gene intersection, margin, independent sigmoid, raw label, requested majority vote and complete dotplot statistic. The original source performs fitting, H5AD loading, X/raw selection, identifier projection, Leiden and rendering; Java does not independently refit those algorithms or reparse H5AD/plot pixels. source/input-view.json records the original loader view. No biological annotation accuracy, paper reproduction or whole-tool equivalence is claimed.\n\nProbabilities are independent sigmoids, not normalized class probabilities. Majority voting changes labels only. Group purity is a separate statistic. The inspected popV0.2.2 caller stores the maximum sigmoid as confidence, although P093 describes majority-vote purity. Preserve this discrepancy. Original prob-match labels may truncate Unassigned to U or another batch-dependent prefix; inspect native-audit.json warnings and the original threshold matrix rather than renaming labels. Models are Python pickles: supply only a local trusted original model. This workflow never downloads a model implicitly.\n\n"+ACTION;
    static final String HELP="""
        celltypist-tools --request REQUEST.json --out NEW_DIRECTORY
        celltypist-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
        celltypist-tools --export-setup NEW_DIRECTORY

        Explicit TRAIN_ANNOTATE or ANNOTATE, original CellTypist1.6.0/1.6.3 CPU.
        Whole H5AD inputs; trusted local original model for ANNOTATE.
        Training, top-gene feature selection, ordinary/fast annotation, dotplots.
        Native Java full scoring, voting and dotplot statistics, with offline VERIFY.
        Linux required for original execution; Windows/Linux for native VERIFY.
        Use and retain the identical packaged producing JAR for saved verification.
        Missing prerequisites SKIP3/exit3; invalid/numerical/integrity failures FAIL2/exit2.
        No native training/Leiden refit or biological annotation accuracy is certified.
        See docs/celltypist-tools.md and exported SETUP.md/request-example.json.
        """;
    public static void main(String[] args){int c=run(args,System.out,System.err);if(c!=0)System.exit(c);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("CellTypist interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")){
                owned=CellTypistRequest.path(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;export(owned);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_CELLTYPIST_SETUP_EXPORT_ONLY","analysis_executed",false));out.println("Exported CellTypist setup: "+owned);return 0;
            }
            if(args.length!=4||!Set.of("--request","--verify").contains(args[0])||!args[2].equals(args[0].equals("--request")?"--out":"--scratch"))throw new IOException("Require --request JSON --out NEW, --verify BUNDLE --scratch NEW, --export-setup NEW or --help");
            Path input=CellTypistRequest.path(args[1]);owned=CellTypistRequest.path(args[3]);directory(owned.getParent());HicProIo.disjoint(input,owned);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# CellTypist warnings and required actions\n\n"+WARNING+'\n',StandardOpenOption.CREATE_NEW);
            if(args[0].equals("--verify")){verify(input,owned,check);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_CELLTYPIST_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}
            else execute(input,owned,check);
            out.println("Completed scoped CellTypist "+(args[0].equals("--verify")?"native verification":"CPU workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError e){
            int code=e instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_CELLTYPIST_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_CELLTYPIST_RESULT";err.println(status+": "+e+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",e.toString(),"required_action",ACTION));if(!Files.exists(owned.resolve("WARNINGS.md")))Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\n"+e+"\n\n"+WARNING,StandardOpenOption.CREATE_NEW);else Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+e+'\n',StandardOpenOption.APPEND);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));}catch(IOException write){err.println("Failure diagnostics could not be saved: "+write);}return code;
        }
    }
    static void export(Path out)throws IOException {
        var rows=new TreeMap<String,Pin>();for(String n:List.of("LOCK.json","bind_runtime.py","workflow.py","SETUP.md","request-example.json","LICENSE-CellTypist-MIT.txt")){Files.write(out.resolve(n),CellTypistRuntime.resource(n),StandardOpenOption.CREATE_NEW);rows.put(n,CellTypistRuntime.asset(n));}
        writeJson(out.resolve("SETUP-MANIFEST.json"),Map.of("kind","CELLTYPIST_SETUP_ASSETS_ONLY","files",rows,"installation_or_analysis_performed",false));Files.writeString(out.resolve("WARNINGS.md"),"# SETUP EXPORT ONLY\n\nNo installation or analysis executed. Read SETUP.md.\n\n"+ACTION,StandardOpenOption.CREATE_NEW);
    }
    static Pin producer(Runnable check)throws IOException {
        try{Path p=Path.of(CellTypistToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the packaged producing JAR for CellTypist execution and native saved verification");return pin(p,1_000_000_000L,check);}catch(java.net.URISyntaxException e){throw new IOException("Producing JAR unavailable",e);}
    }
    static void execute(Path input,Path owned,Runnable check)throws IOException {
        Pin producing=producer(check);Path bundle=Files.createDirectory(owned.resolve("bundle"));Pin originalRequest=pin(input,4_194_304,check);Files.copy(input,bundle.resolve("request.json"));var request=CellTypistRequest.read(bundle.resolve("request.json"));
        var runtime=CellTypistRuntime.open(CellTypistRequest.path(request.get("runtime_binding")),text(request.get("edition")),check);HicProIo.disjoint(runtime.home(),owned);
        var protectedFiles=new LinkedHashMap<Path,Pin>();protectedFiles.put(input,originalRequest);protectedFiles.put(bundle.resolve("request.json"),originalRequest);Files.createDirectory(bundle.resolve("inputs"));
        for(var pair:Map.of("query_h5ad","query.h5ad","train_h5ad","train.h5ad","model_pickle","model.pkl").entrySet())if(!text(request.get(pair.getKey())).isEmpty()){
            Path source=CellTypistRequest.path(request.get(pair.getKey()));HicProIo.disjoint(source,owned);Path target=bundle.resolve("inputs/"+pair.getValue());Pin before=pin(source,CellTypistRequest.limits(request).fileBytes(),check);Files.copy(source,target);if(!pin(target,CellTypistRequest.limits(request).fileBytes(),check).equals(before)||!pin(source,CellTypistRequest.limits(request).fileBytes(),check).equals(before))throw new IOException("Complete CellTypist input changed during capture");protectedFiles.put(source,before);protectedFiles.put(target,before);
        }
        Files.copy(bundle.resolve("request.json"),bundle.resolve("effective-request.json"));
        for(String n:List.of("LOCK.json","bind_runtime.py","workflow.py"))Files.write(bundle.resolve(n),CellTypistRuntime.resource(n),StandardOpenOption.CREATE_NEW);
        Files.copy(runtime.file(),bundle.resolve("runtime-binding.json"));Files.copy(runtime.file().getParent().resolve("probe.json"),bundle.resolve("runtime-probe.json"));
        var environment=new TreeMap<String,String>(Map.of("PATH",runtime.python().getParent()+":/usr/bin:/bin","LC_ALL","C.UTF-8","LANG","C.UTF-8","TZ","UTC","MPLBACKEND","Agg","PYTHONDONTWRITEBYTECODE","1","PYTHONNOUSERSITE","1","OMP_NUM_THREADS","1","OPENBLAS_NUM_THREADS","1","MKL_NUM_THREADS","1"));environment.put("NUMBA_NUM_THREADS","1");environment.put("CELLTYPIST_FOLDER",owned.resolve("celltypist-cache").toString());environment.put("MPLCONFIGDIR",owned.resolve("matplotlib-cache").toString());environment.put("NUMBA_CACHE_DIR",owned.resolve("numba-cache").toString());
        Path work=Files.createDirectory(owned.resolve("workspace"));var command=List.of(runtime.python().toString(),"-I","-B",bundle.resolve("workflow.py").toString(),bundle.toString());writeJson(bundle.resolve("source-command.json"),Map.of("argv",command,"environment",environment,"cwd",work.toString(),"owned",owned.toString()));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);for(var e:protectedFiles.entrySet())if(!pin(e.getKey(),Math.max(CellTypistRequest.limits(request).fileBytes(),4_194_304),check).equals(e.getValue()))throw new IOException("Protected original CellTypist input changed "+e.getKey());};
        NextflowProcess.executeSessionEnvironment(command,environment,bundle.resolve("process"),work,owned,CellTypistRequest.limits(request),integrity,check);
        var audit=CellTypistAudit.run(bundle,check);writeJson(bundle.resolve("native-audit.json"),audit);integrity.verify();
        Files.copy(owned.resolve("WARNINGS.md"),bundle.resolve("WARNINGS.md"));if(!list(audit.get("warnings")).isEmpty()){String message="\n\n# SOURCE LABEL TRUNCATION\n\nOriginal prob-match output contains truncated Unassigned placeholders. Read native-audit.json warnings; preserve the raw source labels and use the threshold matrix to interpret unassigned cells.\n";Files.writeString(owned.resolve("WARNINGS.md"),message,StandardOpenOption.APPEND);Files.writeString(bundle.resolve("WARNINGS.md"),message,StandardOpenOption.APPEND);}
        writeJson(bundle.resolve("producer.json"),Map.of("identity",producing,"retain_actual_producing_jar",true));if(!producer(check).equals(producing))throw new IOException("Actual producing CellTypist JAR changed");
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"files",inventory(bundle,check),"producer",producing,"hashes_authenticate_execution_history",false));
        Path post=Files.createDirectory(owned.resolve("post-capture-verification"));verify(bundle,post,check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_CELLTYPIST_CPU_WORKFLOW","operation",request.get("operation"),"edition",request.get("edition"),"bundle",bundle.toString(),"producer",producing,"whole_goal_complete",false));
    }
    static Map<String,Object> inventory(Path bundle,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0;int count=0;
        try(var walk=Files.walk(bundle)){var it=walk.iterator();while(it.hasNext()){check.run();Path p=it.next();if(++count>100_000)throw new IOException("CellTypist evidence population capacity");if(Files.isSymbolicLink(p))throw new IOException("CellTypist evidence links are forbidden");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;String n=member(bundle.relativize(p).toString().replace('\\','/'));if(n.equals("capture-files.json"))continue;Pin identity=pin(p,2_000_000_000L,check);total=Math.addExact(total,identity.bytes());if(total>100_000_000_000L)throw new IOException("Complete CellTypist evidence byte capacity");rows.put(n,identity);}}return rows;
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws IOException {
        directory(bundle);HicProIo.disjoint(bundle,scratch);if(Files.exists(bundle.resolve("SOURCE-FAILURE.json")))throw new IOException("Source failure prevents bundle admission");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","files","producer","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000L)))throw new IOException("Require identical retained producing JAR and complete CellTypist capture");
        var before=inventory(bundle,check);HicProBundle.same(seal.get("files"),before,"Complete original CellTypist capture changed");
        var request=CellTypistRequest.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"CellTypist original/effective request differs");
        for(String n:List.of("LOCK.json","bind_runtime.py","workflow.py"))if(!pin(bundle.resolve(n),8_388_608,check).equals(CellTypistRuntime.asset(n)))throw new IOException("Saved original workflow asset differs "+n);
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));CellTypistRuntime.verifyDeclaration(binding,text(request.get("edition")));if(!pin(bundle.resolve("runtime-probe.json"),4_194_304,check).equals(fingerprint(binding.get("probe"),4_194_304)))throw new IOException("Saved original import evidence differs");
        var invocation=object(json(bundle.resolve("source-command.json"),4_194_304));keys(invocation,"argv","environment","cwd","owned");var command=strings(invocation.get("argv"));if(command.size()!=5||!command.get(0).equals(binding.get("python"))||!command.subList(1,3).equals(List.of("-I","-B"))||!command.get(3).equals(command.get(4)+"/workflow.py"))throw new IOException("Original CellTypist command differs");
        String owned=text(invocation.get("owned"));if(!command.get(4).equals(owned+"/bundle")||!invocation.get("cwd").equals(owned+"/workspace"))throw new IOException("Original CellTypist execution roots differ");
        HicProBundle.checkProcess(bundle.resolve("process"),command,text(invocation.get("cwd")),owned,CellTypistRequest.limits(request));
        var audit=CellTypistAudit.run(bundle,check);HicProBundle.same(json(bundle.resolve("native-audit.json"),67_108_864),audit,"Recomputed whole native CellTypist audit differs");writeJson(scratch.resolve("native-audit.json"),audit);
        HicProBundle.same(before,inventory(bundle,check),"Original CellTypist capture changed during verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("CellTypist seal changed during verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_CELLTYPIST_VERIFICATION","source_reexecuted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
}
