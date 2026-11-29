/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original whole-SCE workflow and complete portable native neighbourhood audit. */
public final class MiloToolsCli {
    private MiloToolsCli(){ }
    static final String KIND="COMPLETE_ORIGINAL_MILOR_FIXED_EFFECT_WORKFLOW";
    static final List<String> ASSETS=List.of("LOCK.json","SOURCE.json","bind_runtime.py","probe.R","original_guard.R","native_export.R","marker_witness.R","workflow.R","SETUP.md","request-example.json","miloR_1.8.1.tar.gz","miloR_2.0.0.tar.gz","dependencies-1.8.1-explicit.txt","dependencies-2.0.0-explicit.txt","LICENSE-miloR-GPL3.txt");
    static final String ACTION="Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, bundle/source/*-diagnostics.json and bundle/process/process.stderr. Missing, forbidden or unqualified prerequisites: SKIP3/exit3; skip dependent analysis and export setup. Invalid data, capacities, rank deficiency, convergence/nonfinite warnings or changed source/input/runtime: FAIL2/exit2; no complete requested result. Preserve original whole inputs, producing JAR and every partial/failed attempt. Diagnose before a NEW output; do not patch upstream source, subset inputs, repair identifiers/NaN or refresh saved identities to pass.";
    static final String WARNING="Original unchanged miloR1.8.1/2.0.0 performs graph construction, refined centre sampling, fixed-effect negative-binomial/QL abundance fitting, optional sample-aggregated logcounts group markers, annotation and plots. Java independently checks every exported binary neighbourhood, sample count, annotation, expression mean and all four spatial FDR weightings. Java does not independently refit PCA, UMAP, NB/QL or marker models, decode SCE/RDS or compare plot pixels. No biological accuracy, complete paper reproduction, GLMM or cross-species matching is certified.\n\nInputs are trusted local RDS SingleCellExperiment objects with complete unique names, existing logcounts and explicit sample/design/annotation metadata. The workflow never attaches missing metadata, normalizes expression, filters cells/genes or infers an author design. prop is original centre sampling, not external input truncation. Existing embeddings retain all columns: graph/distances use declared dimensions; original neighbour-distance FDR uses all embedding columns. If run_umap is false, an existing two-dimensional UMAP is required.\n\nOriginal finite-source spatial FDR orders raw p-values and explicitly assigns1 to infinite reciprocal connectivity. Annotations use source category order and first ties. K-distance drops all zero distances, including coincident cells; insufficient positive distances withhold the complete result. Original marker grouping can toggle cells back into a later group after overlapping groups. Original marker source assigns NA adjusted P to1 and infinite logFC to0. The workflow retains raw original marker leaves, independently checks the merged source result and withholds completion if those assignments were needed. Dense aggregated inputs can have a constant detected-gene covariate and non-estimable contrasts; no offset is disabled to obtain a pass.\n\nThe exact full private runtime and loaded host libraries are bound before/after execution. Saved verification checks captured bytes and native arithmetic without rerunning R or authenticating execution history. Use the identical retained producing JAR.\n\n"+ACTION;
    static final String HELP="""
        milo-tools --request REQUEST.json --out NEW_DIRECTORY
        milo-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
        milo-tools --export-setup NEW_DIRECTORY

        Original miloR1.8.1/2.0.0; complete trusted SCE RDS inputs, no external subsets.
        Explicit additive fixed-effect design, GRAPH_DA or GRAPH_DA_MARKERS.
        Linux x86_64 original execution; Windows/Linux saved native verification.
        Retain the identical packaged producing JAR for saved verification.
        Missing prerequisites SKIP3/exit3; invalid/numerical/integrity FAIL2/exit2.
        See docs/milo-tools.md, exported SETUP.md and request-example.json.
        """;
    public static void main(String[] a){int c=run(a,System.out,System.err);if(c!=0)System.exit(c);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Milo interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")){
                owned=MiloRequest.path(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;
                for(String n:ASSETS)Files.write(owned.resolve(n),MiloRuntime.resource(n),StandardOpenOption.CREATE_NEW);
                var rows=new TreeMap<String,Pin>();for(String n:ASSETS)rows.put(n,MiloRuntime.asset(n));writeJson(owned.resolve("SETUP-MANIFEST.json"),Map.of("files",rows,"installation_or_analysis_performed",false));Files.writeString(owned.resolve("WARNINGS.md"),"# Milo setup export only\n\n"+WARNING,StandardOpenOption.CREATE_NEW);out.println("Exported Milo setup: "+owned);return 0;
            }
            if(args.length!=4||!Set.of("--request","--verify").contains(args[0])||!args[2].equals(args[0].equals("--request")?"--out":"--scratch"))throw new IOException("Require --request JSON --out NEW, --verify BUNDLE --scratch NEW, --export-setup NEW or --help");
            Path input=MiloRequest.path(args[1]);owned=MiloRequest.path(args[3]);directory(owned.getParent());HicProIo.disjoint(input,owned);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Milo warnings and required actions\n\n"+WARNING+'\n',StandardOpenOption.CREATE_NEW);
            if(args[0].equals("--verify")){verify(input,owned,check);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_MILO_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}else execute(input,owned,check);
            out.println("Completed scoped Milo "+(args[0].equals("--verify")?"native verification":"workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(Exception|LinkageError|OutOfMemoryError e){
            int code=e instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_MILO_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_MILO_RESULT";err.println(status+": "+e+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",e.toString(),"required_action",ACTION));if(!Files.exists(owned.resolve("WARNINGS.md")))Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\n"+e+"\n\n"+WARNING,StandardOpenOption.CREATE_NEW);else Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+e+'\n',StandardOpenOption.APPEND);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));}catch(IOException diagnostic){err.println("Could not save Milo failure diagnostics: "+diagnostic);}return code;
        }
    }
    static Pin producer(Runnable check)throws IOException {
        try{Path p=Path.of(MiloToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Use and retain the packaged producing JAR for original Milo execution/verification");return pin(p,1_000_000_000L,check);}catch(java.net.URISyntaxException e){throw new IOException("Producing Milo JAR unavailable",e);}
    }
    static void execute(Path input,Path owned,Runnable check)throws Exception {
        Pin producing=producer(check);Path bundle=Files.createDirectory(owned.resolve("bundle"));Pin originalRequest=pin(input,4_194_304,check);Files.copy(input,bundle.resolve("request.json"));var request=MiloRequest.read(bundle.resolve("request.json"));
        var runtime=MiloRuntime.open(MiloRequest.path(request.get("runtime_binding")),text(request.get("edition")),check);HicProIo.disjoint(runtime.home(),owned);
        var protectedFiles=new LinkedHashMap<Path,Pin>();protectedFiles.put(input,originalRequest);protectedFiles.put(bundle.resolve("request.json"),originalRequest);Files.createDirectory(bundle.resolve("inputs"));
        Path source=MiloRequest.path(request.get("sce_rds"));HicProIo.disjoint(source,owned);Path target=bundle.resolve("inputs/sce.rds");long cap=MiloRequest.limits(request).fileBytes();Pin before=pin(source,cap,check);Files.copy(source,target);
        if(!pin(target,cap,check).equals(before)||!pin(source,cap,check).equals(before))throw new IOException("Complete Milo input changed during capture");protectedFiles.put(source,before);protectedFiles.put(target,before);
        Files.copy(bundle.resolve("request.json"),bundle.resolve("effective-request.json"));for(String n:ASSETS)Files.write(bundle.resolve(n),MiloRuntime.resource(n),StandardOpenOption.CREATE_NEW);
        Files.copy(runtime.file(),bundle.resolve("runtime-binding.json"));Files.copy(runtime.file().getParent().resolve("probe.json"),bundle.resolve("runtime-probe.json"));
        Path work=Files.createDirectory(owned.resolve("workspace")),tmp=Files.createDirectory(owned.resolve("temporary-source"));
        var environment=Map.ofEntries(Map.entry("PATH",runtime.rscript().getParent()+":/usr/bin:/bin"),Map.entry("LC_ALL","C.UTF-8"),Map.entry("LANG","C.UTF-8"),Map.entry("TZ","UTC"),Map.entry("R_ENVIRON_USER","/dev/null"),Map.entry("R_PROFILE_USER","/dev/null"),Map.entry("OMP_NUM_THREADS","1"),Map.entry("OPENBLAS_NUM_THREADS","1"),Map.entry("MKL_NUM_THREADS","1"),Map.entry("TMPDIR",tmp.toString()));
        var command=List.of(runtime.rscript().toString(),"--vanilla",bundle.resolve("workflow.R").toString(),bundle.toString());writeJson(bundle.resolve("source-command.json"),Map.of("argv",command,"environment",environment,"cwd",work.toString(),"owned",owned.toString()));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);for(var e:protectedFiles.entrySet())if(!pin(e.getKey(),Math.max(cap,4_194_304),check).equals(e.getValue()))throw new IOException("Protected original Milo input changed "+e.getKey());};
        NextflowProcess.executeSessionEnvironment(command,environment,bundle.resolve("process"),work,owned,MiloRequest.limits(request),integrity,check);
        sourceScope(bundle,request);var audit=MiloAudit.run(bundle.resolve("source"),MiloRequest.nativeLimits(request),check);writeJson(bundle.resolve("native-audit.json"),audit);integrity.verify();
        for(var entry:object(audit.get("spatial_weightings")).entrySet()){var metric=object(entry.getValue());long affected=integer(metric.get("source_infinite_reciprocal_assignments"),0,Long.MAX_VALUE);if(affected>0)Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# ORIGINAL RECIPROCAL-CONNECTIVITY ASSIGNMENT\n\n"+entry.getKey()+": original source assigned weight1 to "+affected+" infinite reciprocals. Java preserved the same rule. Inspect native-audit.json and keep the original connectivity values; no replacement metric or missing-input repair is inferred.\n",StandardOpenOption.APPEND);}
        Files.copy(owned.resolve("WARNINGS.md"),bundle.resolve("WARNINGS.md"));writeJson(bundle.resolve("producer.json"),Map.of("identity",producing,"retain_actual_producing_jar",true));if(!producer(check).equals(producing))throw new IOException("Actual producing Milo JAR changed");
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"files",inventory(bundle,check),"producer",producing,"hashes_authenticate_execution_history",false));
        Path post=Files.createDirectory(owned.resolve("post-capture-verification"));verify(bundle,post,check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_MILOR_FIXED_EFFECT_WORKFLOW","operation",request.get("operation"),"edition",request.get("edition"),"producer",producing,"whole_goal_complete",false));
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);if(Files.exists(bundle.resolve("SOURCE-FAILURE.json")))throw new IOException("Original Milo source failure prevents bundle admission");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","files","producer","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000L)))throw new IOException("Require identical retained producing JAR and complete Milo capture");
        var before=inventory(bundle,check);HicProBundle.same(seal.get("files"),before,"Entire original Milo capture differs");
        var request=MiloRequest.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"Milo original/effective request differs");
        for(String n:ASSETS)if(!pin(bundle.resolve(n),8_388_608,check).equals(MiloRuntime.asset(n)))throw new IOException("Saved original Milo workflow asset differs "+n);
        var binding=object(json(bundle.resolve("runtime-binding.json"),67_108_864));MiloRuntime.verifyDeclaration(binding,text(request.get("edition")));if(!pin(bundle.resolve("runtime-probe.json"),4_194_304,check).equals(fingerprint(binding.get("probe"),4_194_304)))throw new IOException("Saved original Milo import evidence differs");
        var invocation=object(json(bundle.resolve("source-command.json"),4_194_304));keys(invocation,"argv","environment","cwd","owned");var command=strings(invocation.get("argv"));
        if(command.size()!=4||!command.get(0).equals(binding.get("rscript"))||!command.get(1).equals("--vanilla")||!command.get(2).equals(command.get(3)+"/workflow.R"))throw new IOException("Original Milo invocation differs");
        String owned=text(invocation.get("owned"));if(!command.get(3).equals(owned+"/bundle")||!invocation.get("cwd").equals(owned+"/workspace"))throw new IOException("Original Milo execution roots differ");
        HicProBundle.checkProcess(bundle.resolve("process"),command,text(invocation.get("cwd")),owned,MiloRequest.limits(request));
        sourceScope(bundle,request);var audit=MiloAudit.run(bundle.resolve("source"),MiloRequest.nativeLimits(request),check);HicProBundle.same(json(bundle.resolve("native-audit.json"),67_108_864),audit,"Recomputed complete native Milo audit differs");writeJson(scratch.resolve("native-audit.json"),audit);
        HicProBundle.same(before,inventory(bundle,check),"Original Milo capture changed during verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("Milo capture seal changed during verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_IMMUTABLE_COMPLETE_NATIVE_MILO_VERIFICATION","source_reexecuted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
    static void sourceScope(Path bundle,Map<?,?> request)throws IOException {
        var c=object(json(bundle.resolve("source/COMPLETED.json"),4_194_304));boolean markers="GRAPH_DA_MARKERS".equals(request.get("operation"));
        String status=markers?"PASS_COMPLETE_ORIGINAL_MILOR_GRAPH_DA_MARKERS_PLOTS_CONTROL":"PASS_COMPLETE_ORIGINAL_MILOR_GRAPH_DA_PLOTS_CONTROL";
        if(!status.equals(c.get("status"))||!request.get("edition").equals(c.get("edition"))||!Boolean.valueOf(markers).equals(c.get("marker_analysis_requested")))throw new IOException("Original Milo did not complete the exact requested operation/edition");
        if(markers){var witness=object(json(bundle.resolve("source/marker-leaf-witness.json"),4_194_304));if(!Boolean.TRUE.equals(witness.get("complete_merged_output_identical_to_original_whole_function")))throw new IOException("Complete original marker-leaf comparison absent");for(Object v:list(witness.get("diagnostics"))){var row=object(v);if(integer(row.get("NA_adjusted_p_assignments"),0,Long.MAX_VALUE)!=0||integer(row.get("infinite_logFC_assignments"),0,Long.MAX_VALUE)!=0||integer(row.get("design_rank"),1,Long.MAX_VALUE)!=integer(row.get("design_columns"),1,Long.MAX_VALUE))throw new IOException("Original marker source needed numerical assignments or a non-estimable model; complete result withheld");}}
    }
    static Map<String,Object> inventory(Path bundle,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0;int count=0;
        try(var walk=Files.walk(bundle)){var it=walk.iterator();while(it.hasNext()){
            check.run();Path p=it.next();if(++count>100_000)throw new IOException("Milo evidence population capacity");if(Files.isSymbolicLink(p))throw new IOException("Milo evidence links are forbidden");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;
            String name=member(bundle.relativize(p).toString().replace('\\','/'));if(name.equals("capture-files.json"))continue;Pin identity=pin(p,2_000_000_000L,check);total=Math.addExact(total,identity.bytes());if(total>100_000_000_000L)throw new IOException("Complete Milo evidence byte capacity");rows.put(name,identity);
        }}return rows;
    }
}
