/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original BOLT quantitative-association execution, whole-result native audit and fresh replay. */
public final class BoltLmmToolsCli {
    private BoltLmmToolsCli() { }
    static final String STATUS="COMPLETE_SCOPED_ORIGINAL_BOLT_LMM_QUANTITATIVE_ASSOCIATIONS";
    static final String ACTION="Check the exit code, COMPLETED.json, WARNINGS.md, FAILURE.json and every job's PROCESS.json, both original traces and complete native sample/variant ledgers. SKIP3/exit3 means skip dependent analyses: separately prepare the permitted exact selected BOLT runtime/provider and bind it on Linux x86_64, or supply the supported original input profile, then retry NEW paths. Keep local WSL disabled. The tested2.3.4 MKL prebuilt crashes; explicitly select --provider gnu-openblas-source during separate preparation. Historical2.1 prebuilt use requires academic noncommercial acknowledgement and private retention. Binding and association never download/install or switch runtime/model/provider. FAIL2/exit2 means no completed job prefix is admitted: correct invalid/ambiguous data, integrity, capacity, process or numerical failures and retry NEW paths. Every declared quantitative job, PLINK sample/SNP and imputed record is captured and audited; no row sampling. Original2.1 versus2.3.4 non-model-SNP missingness filtering, invalid projected-SNP states, approximate infinitesimal effects and tail displays remain distinct. BGEN native audit covers the actual2.3.4 zlib/layout2/unphased/diploid8-bit path and source mean filling; other BGEN paths are explicit skips. Numeric inputs must be finite complete decimal tokens; ambiguous duplicate FAM/phenotype/covariate/sample identifiers fail without silent overwrite. Valid source warning decisions require explicit retain-source-warnings; numerical nonconvergence always fails, including source CG blocks that reach their limit without a warning. Native verification recomputes all input masks, identities, output coverage, metadata and rounded statistic/probability/effect closure from captured original tables; it does not refit the original mixed model or authenticate execution. Fresh --replay-original reexecutes all jobs and compares every association table and native ledger byte on a compatible qualified host; times/PIDs/traces remain separate. Keep the identical producing JAR, actual study inputs and permitted runtime/binding. Monitor limits cover owned root/observed children, periodic whole-capture/member/file size and per-job worker/census wall time; no hard OS RAM/CPU quota or guarantee about escaped children. Java whole-population projection requires adequate heap; exhaustion fails without a completed prefix. The workflow does not construct author-specific phenotype/GAM/LOCO expression PCs, cis windows, PLINK fallback, sex strata or METAL combinations; these require explicit separate work. BOLT-REML, logistic association, source/provider equivalence, author biological replication, whole-package and whole-goal completion are not claimed.";
    static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --export-preparation NEW\njava -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --bind-runtime ORIGINAL_BOLT --build-record BUILD.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --request REQUEST.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --verify SAVED\njava -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --replay-original SAVED --runtime BINDING.json --out NEW";
    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path root=null;boolean created=false;
        try {
            if(args.length==1 && args[0].equals("--help")) {emit(out,HELP+"\n"+ACTION);return 0;}
            if(args.length==2 && args[0].equals("--verify")) {verify(Path.of(args[1]).toAbsolutePath().normalize(),"COMPLETED.json");emit(out,"Complete native BOLT input/table audit passed; original mixed models were not reexecuted.\n"+ACTION);return 0;}
            boolean export=args.length==2 && args[0].equals("--export-preparation");
            boolean bind=args.length==6 && args[0].equals("--bind-runtime") && args[2].equals("--build-record") && args[4].equals("--out");
            boolean analysis=args.length==4 && args[0].equals("--request") && args[2].equals("--out");
            boolean replay=args.length==6 && args[0].equals("--replay-original") && args[2].equals("--runtime") && args[4].equals("--out");
            if(!export && !bind && !analysis && !replay)throw new IOException(HELP);
            root=Path.of(args[args.length-1]).toAbsolutePath().normalize();directory(root.getParent());Files.createDirectory(root);created=true;
            Files.writeString(root.resolve("WARNINGS.md"),"# BOLT-LMM warnings and required actions\n\n**Check exit status and COMPLETED.json before using any result.**\n\n**SKIP3 / exit3: ANALYSIS SKIPPED.** Provide the exact permitted prerequisite/profile separately; retry NEW paths.\n\n**FAIL2 / exit2: NO RESULT ADMITTED.** Inspect every original trace and complete native ledger; correct data, integrity, capacity or numerical failure. No completed job prefix or hidden PLINK fallback.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(export) {BoltLmmWorkflowRuntime.export(root);writeJson(root.resolve("PREPARATION-EXPORTED.json"),Map.of("resources",BoltLmmWorkflowRuntime.resourcePins(),"installation_performed",false,"analysis_executed",false));emit(out,"Explicit BOLT preparation helpers/locks exported; no installation or association.\n"+ACTION);return 0;}
            if(bind) {BoltLmmWorkflowRuntime.bind(Path.of(args[1]),Path.of(args[3]),root);writeJson(root.resolve("BINDING-COMPLETED.json"),Map.of("binding",pin(root.resolve("runtime-binding.json"),8_388_608,()->{}),"analysis_executed",false));emit(out,"Exact original-control BOLT provider bound.\n"+ACTION);return 0;}
            Path previous=null;
            if(replay) {previous=Path.of(args[1]).toAbsolutePath().normalize();verify(previous,"COMPLETED.json");var saved=BoltLmmWorkflowData.request(previous.resolve("captured-request.json"),previous);
                writeJson(root.resolve("request.json"),BoltLmmWorkflowData.replay(saved,Path.of(args[3]).toAbsolutePath().normalize()));}
            else BoltLmmWorkflowData.copy(Path.of(args[1]).toAbsolutePath().normalize(),root.resolve("request.json"),8_388_608);
            var request=BoltLmmWorkflowData.request(root.resolve("request.json"),null);var context=new BoltLmmWorkflowRuntime.Context(request.runtime());
            if(!context.edition.equals(request.edition()))throw new BoltLmmWorkflowData.Unavailable("Selected BOLT request and exact runtime edition differ; no historical/current substitution");
            Pin producer=producer();request=BoltLmmWorkflowData.capture(request,root);var inputPins=inputs(root,request);Files.createDirectory(root.resolve("jobs"));
            ScenicWorkflowProcess.footprint(root,request.bounds().process());
            for(int i=0;i<request.jobs().size();i++) {
                var job=request.jobs().get(i);Path folder=job(root,i);Files.createDirectory(folder);Files.createDirectory(folder.resolve("worker"));Files.createDirectory(folder.resolve("native"));
                var snapshot=BoltLmmWorkflowInputs.census(request,job);writeJson(folder.resolve("PREFLIGHT.json"),snapshot.summary());
                BoltLmmWorkflowData.lists(request,job,folder);context.full();
                var command=BoltLmmWorkflowData.arguments(request,job,folder.resolve("worker"),context.executable);
                writeJson(folder.resolve("COMMAND.json"),Map.of("argv",command,"edition",request.edition(),"job",job.get("id"),"original_mode",job.get("mode")));
                var process=new LinkedHashMap<String,Object>();Path fixed=root;var limits=request.bounds().process();long[] checked={0};int exit;
                try {exit=BoltLmmWorkflowRuntime.execute(context.executable,command,folder,(int)integer(job.get("num_threads"),1,1024),limits,process,()->{
                    context.quick();if(System.nanoTime()-checked[0]>1_000_000_000L){checked[0]=System.nanoTime();ScenicWorkflowProcess.footprint(fixed,limits);}
                });}finally{writeJson(folder.resolve("PROCESS.json"),process);}
                if(exit!=0)throw new IOException("Original BOLT job "+job.get("id")+" failed, exit="+exit+"; inspect both traces; no job prefix/provider/model fallback admitted");
                context.full();BoltLmmWorkflowRuntime.same(inputPins,inputs(root,request),"Complete captured BOLT input set changed during original execution");
                BoltLmmWorkflowAudit.audit(request,job,folder,true,snapshot);ScenicWorkflowProcess.footprint(root,request.bounds().process());
            }
            writeJson(root.resolve("SOURCE-EXECUTION.json"),Map.of("schema_version",1,"profile",BoltLmmWorkflowRuntime.PROFILE,"edition",request.edition(),"complete_jobs",request.jobs().size(),"original_source_patched",false,"author_recipe_reproduced",false));
            if(previous!=null)compare(previous,root,request);
            if(!producer.equals(producer()))throw new IOException("Producing BOLT project JAR changed during complete execution");
            writeJson(root.resolve("CANDIDATE.json"),Map.of("schema_version",1,"status",STATUS,"profile",BoltLmmWorkflowRuntime.PROFILE,"producer",producer,
                "files",inventory(root,request),"native_verify_reexecutes_original",false,"author_recipe_reproduced",false,"whole_goal_complete",false));
            verify(root,"CANDIDATE.json");Files.move(root.resolve("CANDIDATE.json"),root.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            emit(out,"Every declared original BOLT quantitative association and native audit completed: "+root+"\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure) {
            int code=failure instanceof BoltLmmWorkflowData.Unavailable || failure instanceof AccessDeniedException?3:2;
            emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try {
                if(Files.exists(root.resolve("COMPLETED.json")))Files.move(root.resolve("COMPLETED.json"),root.resolve("COMPLETED-UNADMITTED.json"));
                writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));
                Files.writeString(root.resolve("WARNINGS.md"),"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);
            }catch(IOException diagnostic){emit(err,"Retain this failed attempt; some diagnostics could not be written: "+diagnostic);}return code;
        }
    }
    static Path job(Path root,int index) { return root.resolve("jobs/job-"+String.format(Locale.ROOT,"%05d",index)); }
    private static Pin producer() throws Exception {
        Path file=Path.of(BoltLmmToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();
        if(!Files.isRegularFile(file))throw new BoltLmmWorkflowData.Unavailable("Use the assembled producing project JAR for original BOLT association and native saved verification");
        return pin(file,1_000_000_000,()->{});
    }
    private static Map<String,Object> files(Path root,BoltLmmWorkflowData.Request r) throws IOException {
        var entries=tree(root,r.bounds().files(),r.bounds().outputBytes(),r.bounds().memberBytes(),()->{});var result=new TreeMap<String,Object>();
        for(var e:entries.entrySet()){if(!e.getValue().kind().equals("file"))throw new IOException("Self-contained original BOLT captures require regular files");result.put(e.getKey(),e.getValue().pin());}return result;
    }
    private static Map<String,Object> inventory(Path root,BoltLmmWorkflowData.Request r) throws IOException {
        var result=new TreeMap<>(files(root,r));result.remove("CANDIDATE.json");result.remove("COMPLETED.json");return result;
    }
    private static Map<String,Object> inputs(Path root,BoltLmmWorkflowData.Request r) throws IOException { return files(root.resolve("inputs"),r); }
    static void verify(Path root,String marker) throws Exception {
        directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed original BOLT capture has no admitted result");
        var m=object(json(root.resolve(marker),67_108_864));keys(m,"schema_version","status","profile","producer","files","native_verify_reexecutes_original","author_recipe_reproduced","whole_goal_complete");integer(m.get("schema_version"),1,1);
        if(!STATUS.equals(m.get("status")) || !BoltLmmWorkflowRuntime.PROFILE.equals(m.get("profile")) || !Boolean.FALSE.equals(m.get("native_verify_reexecutes_original"))
            || !Boolean.FALSE.equals(m.get("author_recipe_reproduced")) || !Boolean.FALSE.equals(m.get("whole_goal_complete")))throw new IOException("Saved BOLT completion scope differs");
        if(!producer().equals(fingerprint(m.get("producer"),1_000_000_000)))throw new IOException("Native BOLT verification requires the identical producing project JAR");
        var r=BoltLmmWorkflowData.request(root.resolve("captured-request.json"),root);var binding=BoltLmmWorkflowRuntime.binding(root.resolve("runtime-binding.json"),false);
        if(!r.edition().equals(binding.get("edition")))throw new IOException("Saved BOLT edition/runtime differs");
        BoltLmmWorkflowRuntime.same(m.get("files"),inventory(root,r),"Complete saved BOLT capture identity differs");
        if(!utf8(bytes(root.resolve("WARNINGS.md"),1_048_576)).contains(ACTION))throw new IOException("Prominent original BOLT warning/recovery text differs");
        var execution=object(json(root.resolve("SOURCE-EXECUTION.json"),1_048_576));
        BoltLmmWorkflowRuntime.same(Map.of("schema_version",1,"profile",BoltLmmWorkflowRuntime.PROFILE,"edition",r.edition(),"complete_jobs",r.jobs().size(),"original_source_patched",false,"author_recipe_reproduced",false),execution,"Original BOLT saved execution scope differs");
        for(int i=0;i<r.jobs().size();i++) {
            var process=object(json(job(root,i).resolve("PROCESS.json"),8_388_608));integer(process.get("process_exit_code"),0,0);
            for(Object row:list(process.get("owned_processes")))if(!Boolean.FALSE.equals(object(row).get("same_identity_alive")))throw new IOException("Saved BOLT worker had live owned processes");
            BoltLmmWorkflowAudit.audit(r,r.jobs().get(i),job(root,i),false);
        }
    }
    private static void compare(Path before,Path after,BoltLmmWorkflowData.Request r) throws IOException {
        var files=new ArrayList<String>();
        for(int i=0;i<r.jobs().size();i++) {
            String prefix=String.format(Locale.ROOT,"jobs/job-%05d/",i);
            for(String name:List.of("bed","dosage","impute","bgen"))if(Files.exists(after.resolve(prefix+"worker/"+name+".stats")))files.add(prefix+"worker/"+name+".stats");
            for(String name:List.of("samples.jsonl","input-variants.jsonl","input-census.json","variants.jsonl","SUMMARY.json"))files.add(prefix+"native/"+name);
        }
        for(String name:files)if(Files.mismatch(before.resolve(name),after.resolve(name))!=-1)throw new IOException("Fresh complete original BOLT replay differs: "+name+"; no replay result admitted");
        writeJson(after.resolve("REPLAY-COMPARISON.json"),Map.of("status","PASS_FRESH_COMPLETE_ORIGINAL_BOLT_REPLAY","source_reexecuted",true,"complete_files_compared",files,
            "comparison","Every association table and native ledger byte, without tolerance, normalization, row sampling or omitted job. Original timing/PID/host traces remain separately retained.","author_recipe_reproduced",false));
    }
    private static void emit(PrintStream stream,String value) { stream.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8)); }
}
