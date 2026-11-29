/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original whole-SCE workflow and complete portable native neighbourhood audit. */
public final class SlingshotToolsCli {
    private SlingshotToolsCli(){ }
    static final String KIND="COMPLETE_ORIGINAL_SLINGSHOT_LINEAGES_CURVES_WORKFLOW";
    static final List<String> ASSETS=List.of("LOCK.json","SOURCE.json","bind_runtime.py","probe.R","original_guard.R","native_export.R","workflow.R","prepare_runtime.py","graphics_prepare.R","SETUP.md","request-example.json","slingshot_2.10.0.tar.gz","TrajectoryUtils_1.10.1.tar.gz","princurve_2.1.6.tar.gz","DelayedMatrixStats_1.24.0.tar.gz","sparseMatrixStats_1.14.0.tar.gz","dependencies-explicit.txt","LICENSE-Artistic-2.0.txt","LICENSE-GPL-2.txt","LICENSE-GPL-3.txt","LICENSE-DelayedMatrixStats-MIT.txt","LICENSE-sparseMatrixStats-MIT.txt");
    static final String ACTION="Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, bundle/source/*-diagnostics.json, bundle/source/convergence.json, bundle/source/rank-*.json and bundle/process/process.stderr. Missing, forbidden or unqualified prerequisites: SKIP3/exit3; skip dependent analysis and export setup. Invalid data, capacity, nonfinite arithmetic, original numerical warnings, unproven convergence or changed input/source/runtime: FAIL2/exit2; no complete requested result. Preserve every original input, actual producing JAR, warning and partial/failed model. Diagnose before a NEW output; no source patches, external input subsets, nonfinite/identifier repairs, silent parameter changes or saved-identity refreshes.";
    static final String WARNING="Original unchanged Slingshot2.10.0 / TrajectoryUtils1.10.1 / princurve2.1.6 builds lineage trees and fits simultaneous principal curves. Native Java checks complete mean centers, covariances, simple/full/diagonal cluster distances, source-positive floor, overlapping initial lineage weights, typed final pseudotime assignments and the original objective/stopping rule. Java does not independently reconstruct the MST or refit splines/principal curves, parse raw RDS or compare plot pixels. No complete paper or tradeSeq expression test is reproduced. Only P073 reports edition2.10.0; other paper editions/commands are unreported.\n\nThe input is a trusted local RDS list with exact names embedding and clusters: a complete finite numeric embedding matrix and aligned hard labels or nonnegative numeric cluster matrix. No expression normalization, embedding inference or external cell/feature selection occurs. Completely anonymous axes may acquire names in the original source; partial empty/duplicate/misaligned supplied names and missing labels are refused. All original rows are retained. Zero total lineage weight makes the original global rank normalizer nonfinite and receives FAIL2; verify authoritative cluster assignments or qualify an upstream method supporting the complete population. Do not remove cells or invent labels to pass. Ordinary per-lineage pseudotime NA with positive total row weight is retained. Original assignment NA is a typed structural mask, not an arbitrary NaN repair. Initial lineage weights overlap and need not sum to one. Original weight updates use NA masks and explicitly assign masked NaN weights to1 and NA weights to0 before clipping/reassignment; these unchanged source algorithm rules do not admit nonfinite inputs or arbitrary nonfinite final outputs.\n\nMST mean centers normalize cluster weights within each assigned cell; curve initialization uses raw column weights. The original automatic distance selector counts matrix element-value frequencies with table(clusters), not per-cluster cell counts. The original positive-distance floor is retained. Full-covariance Java verification requires reciprocal1-norm condition>=1e-10; singular/ill-conditioned cases receive no ridge or pseudo-inverse. Structural infinite graph-edge confidence is retained as source metadata, not a repaired model statistic.\n\nOriginal getCurves returns no convergence flag and may stop at maxit silently. Separate whole original prefix calls recover its exact stopping rule, and every default smooth.spline call is independently replayed using the previous internal curve weights. The complete original primary result is retained; unproven convergence or a needed default-spline fallback withholds completion. The supplied maximum_iterations and threshold stay explicit; no automatic increase occurs. Prefix replay costs grow quadratically in that limit and may exceed declared capacities. Original approx_points defaults remain intact and do not remove input cells.\n\nThe complete private runtime, loaded host libraries and original157 definitions are checked. Saved verification checks bytes and native arithmetic using the identical actual producing JAR without rerunning R or authenticating execution history.\n\n"+ACTION;
    static final String HELP="""
        slingshot-tools --request REQUEST.json --out NEW_DIRECTORY
        slingshot-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
        slingshot-tools --export-setup NEW_DIRECTORY

        Original Slingshot2.10.0 lineage/curve fitting with complete native audits.
        Complete trusted embedding/labels RDS; explicit root/end and fit settings.
        Linux x86_64 execution; Windows/Linux saved native verification.
        Missing prerequisite SKIP3/exit3; invalid/numerical/integrity FAIL2/exit2.
        Retain the identical actual producing JAR, including for failed attempts.
        See docs/slingshot-tools.md, exported SETUP.md and request-example.json.
        """;
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Slingshot interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")){
                owned=SlingshotRequest.path(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;
                for(String n:ASSETS)Files.write(owned.resolve(n),SlingshotRuntime.resource(n),StandardOpenOption.CREATE_NEW);
                var rows=new TreeMap<String,Pin>();for(String n:ASSETS)rows.put(n,SlingshotRuntime.asset(n));writeJson(owned.resolve("SETUP-MANIFEST.json"),Map.of("files",rows,"installation_or_analysis_performed",false));Files.writeString(owned.resolve("WARNINGS.md"),"# Slingshot setup export only\n\n"+WARNING,StandardOpenOption.CREATE_NEW);out.println("Exported Slingshot setup: "+owned);return 0;
            }
            if(args.length!=4||!Set.of("--request","--verify").contains(args[0])||!args[2].equals(args[0].equals("--request")?"--out":"--scratch"))throw new IOException("Require --request JSON --out NEW, --verify BUNDLE --scratch NEW, --export-setup NEW or --help");
            Path input=SlingshotRequest.path(args[1]);owned=SlingshotRequest.path(args[3]);directory(owned.getParent());HicProIo.disjoint(input,owned);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Slingshot warnings and required actions\n\n"+WARNING+'\n',StandardOpenOption.CREATE_NEW);
            if(args[0].equals("--verify")){verify(input,owned,check);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_SLINGSHOT_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}else execute(input,owned,check);
            out.println("Completed scoped Slingshot "+(args[0].equals("--verify")?"native verification":"workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(Exception|LinkageError|OutOfMemoryError e){
            int code=e instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_SLINGSHOT_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_SLINGSHOT_RESULT";err.println(status+": "+e+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",e.toString(),"required_action",ACTION));if(!Files.exists(owned.resolve("WARNINGS.md")))Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\n"+e+"\n\n"+WARNING,StandardOpenOption.CREATE_NEW);else Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+e+'\n',StandardOpenOption.APPEND);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));}catch(IOException diagnostic){err.println("Could not save Slingshot failure diagnostics: "+diagnostic);}return code;
        }
    }
    static Pin producer(Runnable check)throws IOException {
        try{Path p=Path.of(SlingshotToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the packaged producing JAR for original Slingshot execution/verification");return pin(p,1_000_000_000L,check);}catch(java.net.URISyntaxException e){throw new IOException("Producing Slingshot JAR unavailable",e);}
    }
    static void execute(Path input,Path owned,Runnable check)throws Exception {
        Pin producing=producer(check);Path bundle=Files.createDirectory(owned.resolve("bundle"));Pin originalRequest=pin(input,4_194_304,check);Files.copy(input,bundle.resolve("request.json"));var request=SlingshotRequest.read(bundle.resolve("request.json"));
        var runtime=SlingshotRuntime.open(SlingshotRequest.path(request.get("runtime_binding")),text(request.get("edition")),check);HicProIo.disjoint(runtime.home(),owned);
        var protectedFiles=new LinkedHashMap<Path,Pin>();protectedFiles.put(input,originalRequest);protectedFiles.put(bundle.resolve("request.json"),originalRequest);Files.createDirectory(bundle.resolve("inputs"));
        Path source=SlingshotRequest.path(request.get("embedding_labels_rds"));HicProIo.disjoint(source,owned);if(!Files.exists(source,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing complete trusted embedding/labels RDS; provide the original input or skip dependent analysis");Path target=bundle.resolve("inputs/embedding-labels.rds");long cap=SlingshotRequest.limits(request).fileBytes();Pin before=pin(source,cap,check);Files.copy(source,target);
        if(!pin(target,cap,check).equals(before)||!pin(source,cap,check).equals(before))throw new IOException("Complete Slingshot input changed during capture");protectedFiles.put(source,before);protectedFiles.put(target,before);
        Files.copy(bundle.resolve("request.json"),bundle.resolve("effective-request.json"));for(String n:ASSETS)Files.write(bundle.resolve(n),SlingshotRuntime.resource(n),StandardOpenOption.CREATE_NEW);
        Files.copy(runtime.file(),bundle.resolve("runtime-binding.json"));Files.copy(runtime.file().getParent().resolve("probe.json"),bundle.resolve("runtime-probe.json"));
        Path work=Files.createDirectory(owned.resolve("workspace"));
        var environment=Map.ofEntries(Map.entry("PATH",runtime.rscript().getParent()+":/usr/bin:/bin"),Map.entry("LC_ALL","C.UTF-8"),Map.entry("LANG","C.UTF-8"),Map.entry("TZ","UTC"),Map.entry("R_ENVIRON_USER","/dev/null"),Map.entry("R_PROFILE_USER","/dev/null"),Map.entry("OMP_NUM_THREADS","1"),Map.entry("OPENBLAS_NUM_THREADS","1"),Map.entry("MKL_NUM_THREADS","1"),Map.entry("TMPDIR",work.toString()));
        var command=List.of(runtime.rscript().toString(),"--vanilla",bundle.resolve("workflow.R").toString(),bundle.toString());writeJson(bundle.resolve("source-command.json"),Map.of("argv",command,"environment",environment,"cwd",work.toString(),"owned",owned.toString()));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);for(var e:protectedFiles.entrySet())if(!pin(e.getKey(),Math.max(cap,4_194_304),check).equals(e.getValue()))throw new IOException("Protected original Slingshot input changed "+e.getKey());};
        NextflowProcess.executeSessionEnvironment(command,environment,bundle.resolve("process"),work,owned,SlingshotRequest.limits(request),integrity,check);
        sourceScope(bundle,request);var audit=SlingshotAudit.run(bundle,request,check);writeJson(bundle.resolve("native-audit.json"),audit);integrity.verify();
        long missing=integer(audit.get("structural_missing_pseudotimes"),0,Long.MAX_VALUE);if(missing>0)Files.writeString(owned.resolve("WARNINGS.md"),"\n\nSTRUCTURAL PSEUDOTIME ASSIGNMENTS: "+missing+" original default pseudotimes are missing because the corresponding final curve weight is zero. Keep the structural mask and separate unmasked curve lambda; no imputation is inferred.\n",StandardOpenOption.APPEND);
        Files.copy(owned.resolve("WARNINGS.md"),bundle.resolve("WARNINGS.md"));writeJson(bundle.resolve("producer.json"),Map.of("identity",producing,"retain_actual_producing_jar",true));if(!producer(check).equals(producing))throw new IOException("Actual producing Slingshot JAR changed");
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"files",inventory(bundle,check),"producer",producing,"hashes_authenticate_execution_history",false));
        Path post=Files.createDirectory(owned.resolve("post-capture-verification"));verify(bundle,post,check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_SLINGSHOT_LINEAGES_CURVES_WORKFLOW","operation",request.get("operation"),"edition",request.get("edition"),"producer",producing,"whole_goal_complete",false));
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);if(Files.exists(bundle.resolve("SOURCE-FAILURE.json")))throw new IOException("Original Slingshot source failure prevents bundle admission");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","files","producer","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000L)))throw new IOException("Require identical retained producing JAR and complete Slingshot capture");
        var before=inventory(bundle,check);HicProBundle.same(seal.get("files"),before,"Entire original Slingshot capture differs");
        var request=SlingshotRequest.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"Slingshot original/effective request differs");
        for(String n:ASSETS)if(!pin(bundle.resolve(n),8_388_608,check).equals(SlingshotRuntime.asset(n)))throw new IOException("Saved original Slingshot workflow asset differs "+n);
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));SlingshotRuntime.verifyDeclaration(binding,text(request.get("edition")));if(!pin(bundle.resolve("runtime-probe.json"),4_194_304,check).equals(fingerprint(binding.get("probe"),4_194_304)))throw new IOException("Saved original Slingshot import evidence differs");
        var invocation=object(json(bundle.resolve("source-command.json"),4_194_304));keys(invocation,"argv","environment","cwd","owned");var command=strings(invocation.get("argv"));
        if(command.size()!=4||!command.get(0).equals(binding.get("rscript"))||!command.get(1).equals("--vanilla")||!command.get(2).equals(command.get(3)+"/workflow.R"))throw new IOException("Original Slingshot invocation differs");
        String owned=text(invocation.get("owned"));if(!command.get(3).equals(owned+"/bundle")||!invocation.get("cwd").equals(owned+"/workspace"))throw new IOException("Original Slingshot execution roots differ");
        HicProBundle.checkProcess(bundle.resolve("process"),command,text(invocation.get("cwd")),owned,SlingshotRequest.limits(request));
        sourceScope(bundle,request);var audit=SlingshotAudit.run(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-audit.json"),67_108_864),audit,"Recomputed complete native Slingshot audit differs");writeJson(scratch.resolve("native-audit.json"),audit);
        HicProBundle.same(before,inventory(bundle,check),"Original Slingshot capture changed during verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("Slingshot capture seal changed during verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_SLINGSHOT_VERIFICATION","source_reexecuted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
    static void sourceScope(Path bundle,Map<?,?> request)throws IOException {
        var c=object(json(bundle.resolve("source/COMPLETED.json"),4_194_304));
        if(!"PASS_COMPLETE_ORIGINAL_SLINGSHOT_LINEAGES_CURVES".equals(c.get("status"))||!request.get("edition").equals(c.get("edition"))||!Boolean.TRUE.equals(c.get("all_original_cells_retained"))||!Boolean.TRUE.equals(c.get("source_namespace_unchanged"))||!Boolean.TRUE.equals(c.get("all_original_rank_normalizers_finite")))throw new IOException("Original Slingshot did not complete the exact requested operation/edition with finite global ranks");
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));String home=text(binding.get("runtime_home"))+"/";var runtimeFiles=object(binding.get("runtime_files"));var hostFiles=object(binding.get("host_files"));
        for(var e:object(json(bundle.resolve("source/actual-mapped-files.json"),67_108_864)).entrySet()){
            String name=text(e.getKey());Object row=name.startsWith(home)?runtimeFiles.get(name.substring(home.length())):hostFiles.get(name);
            if(row==null||!fingerprint(e.getValue(),2_000_000_000L).equals(fingerprint(row,2_000_000_000L)))throw new IOException("Original analysis mapped an unbound or changed runtime/host file: "+name+"; preserve this attempt and diagnose before a NEW binding");
        }
    }
    static Map<String,Object> inventory(Path bundle,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0;int count=0;
        try(var walk=Files.walk(bundle)){var it=walk.iterator();while(it.hasNext()){
            check.run();Path p=it.next();if(++count>100_000)throw new IOException("Slingshot evidence population capacity");if(Files.isSymbolicLink(p))throw new IOException("Slingshot evidence links are forbidden");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;
            String name=member(bundle.relativize(p).toString().replace('\\','/'));if(name.equals("capture-files.json"))continue;Pin identity=pin(p,2_000_000_000L,check);total=Math.addExact(total,identity.bytes());if(total>100_000_000_000L)throw new IOException("Complete Slingshot evidence byte capacity");rows.put(name,identity);
        }}return rows;
    }
}
