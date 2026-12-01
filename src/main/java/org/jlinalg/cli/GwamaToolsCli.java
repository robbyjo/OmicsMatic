/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original GWAMA cohort execution, portable Java audit and fresh original replay. */
public final class GwamaToolsCli {
    private GwamaToolsCli() { }
    static final String STATUS="COMPLETE_SCOPED_ORIGINAL_GWAMA222_COHORT";
    static final String ACTION="Read WARNINGS.md, FAILURE.json, source/PROCESS.json, all six source/worker traces, and native/diagnostics.jsonl and contributions.jsonl. Missing, forbidden or unsupported prerequisites/profiles: SKIP3/exit3; skip dependent analysis, separately provide a permitted exact executable/BUILD.json and bind it, then retry NEW paths. Invalid data, integrity, capacity, process, interruption or numerical failure: FAIL2/exit2; no completed prefix. No binding/analysis command downloads or installs. Original source row exclusions require explicit retain-source-decisions; choose reject-source-errors to refuse all source error groups. All declared cohorts and rows are audited, including rejected, filtered and duplicate rows. Original identifiers, positional aliases, first-marker ordering, missing N/EAF states, direction '?' ambiguity, binary lower-CI SE conversion, source GC median indices and raw diagnostics are preserved. Filters plus input genomic control and undefined GC populations fail or skip explicitly; no silent flag removal, generic estimator substitution or source patch. Native --verify recomputes the whole input census, contributions and numeric audit from captured original outputs; it does not reexecute or authenticate the C++ program. Use --replay-original for fresh complete source reexecution and literal byte comparison on the same qualified platform. Retain the identical producing JAR, permitted runtime/binding and actual study inputs. Output numeric tokens and full native values remain separate; known nonfinite representation states and tail differences are labeled, never repaired. The original version command reports 2.2.2; the stale 2.1 analysis-log label does not supply historical 2.1. Paper-specific cohort selection, LDSC SE preparation, MAF exclusions, sensitivity-lead selection, overlap correction, METAL and PRS workflows remain explicit separate work. Binary/build fingerprints establish saved integrity, not build authenticity, host libraries or CPU. Process limits monitor owned root/observed children, periodic workspace/member/file sizes and worker wall time; no hard OS RAM/CPU quota or guarantee about escaped children. Whole-cohort Java projection requires adequate heap; exhaustion fails without a completed prefix. Keep local WSL disabled. This workflow makes no author-recipe or whole-goal completion claim.";
    static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.GwamaToolsCli --export-preparation NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GwamaToolsCli --bind-runtime ORIGINAL_EXECUTABLE --build-record BUILD.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GwamaToolsCli --request REQUEST.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GwamaToolsCli --verify SAVED\njava -cp omicsmatic.jar org.jlinalg.cli.GwamaToolsCli --replay-original SAVED --runtime BINDING.json --out NEW";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path root=null;boolean created=false;
        try{
            if(args.length==1&&args[0].equals("--help")){emit(out,HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]).toAbsolutePath().normalize(),"COMPLETED.json");emit(out,"Native complete GWAMA input/table audit passed; original C++ was not reexecuted.\n"+ACTION);return 0;}
            boolean export=args.length==2&&args[0].equals("--export-preparation");
            boolean bind=args.length==6&&args[0].equals("--bind-runtime")&&args[2].equals("--build-record")&&args[4].equals("--out");
            boolean analyse=args.length==4&&args[0].equals("--request")&&args[2].equals("--out");
            boolean replay=args.length==6&&args[0].equals("--replay-original")&&args[2].equals("--runtime")&&args[4].equals("--out");
            if(!export&&!bind&&!analyse&&!replay)throw new IOException(HELP);
            root=Path.of(args[args.length-1]).toAbsolutePath().normalize();directory(root.getParent());Files.createDirectory(root);created=true;
            Files.writeString(root.resolve("WARNINGS.md"),"# GWAMA warnings and required actions\n\n**Check the exit code and completion marker before using any output.**\n\n- SKIP3 / exit 3: skip dependent analysis; separately provide the permitted exact prerequisite or supported profile and retry a NEW directory.\n- FAIL2 / exit 2: no result is admitted; inspect FAILURE.json and every original trace, correct data/integrity/capacity or numerical problems, and retry a NEW directory.\n- Read every source error and the complete contribution ledger. Explicit retain-source-decisions permits reconciled source exclusions; it does not restore excluded observations.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(export){GwamaWorkflowRuntime.export(root);writeJson(root.resolve("PREPARATION-EXPORTED.json"),Map.of("installation_performed",false,"analysis_executed",false,"resources",GwamaWorkflowRuntime.RESOURCES));emit(out,"Explicit original GWAMA preparation helper/lock exported; no installation or analysis.\n"+ACTION);return 0;}
            if(bind){GwamaWorkflowRuntime.bind(Path.of(args[1]),Path.of(args[3]),root);writeJson(root.resolve("BINDING-COMPLETED.json"),Map.of("binding",pin(root.resolve("runtime-binding.json"),8_388_608,()->{}),"analysis_executed",false));emit(out,"Original GWAMA binding complete.\n"+ACTION);return 0;}
            Path previous=null;
            if(replay){previous=Path.of(args[1]).toAbsolutePath().normalize();verify(previous,"COMPLETED.json");writeJson(root.resolve("request.json"),GwamaWorkflowData.replayRequest(previous,Path.of(args[3]).toAbsolutePath().normalize()));}
            else GwamaWorkflowData.copy(Path.of(args[1]).toAbsolutePath().normalize(),root.resolve("request.json"),4_194_304);
            var r=GwamaWorkflowData.request(root.resolve("request.json"));var runtime=new GwamaWorkflowRuntime.Context(r.runtime());Pin producer=producer();
            GwamaWorkflowData.copy(r.runtime(),root.resolve("runtime-binding.json"),8_388_608);var inputs=GwamaWorkflowData.capture(r,root);GwamaWorkflowAudit.preflight(root,r,runtime.system);
            Files.createDirectory(root.resolve("source"));Files.createDirectory(root.resolve("source/worker"));var process=new LinkedHashMap<String,Object>();Path fixed=root;long[] checked={0};int exit;
            try{exit=GwamaWorkflowRuntime.execute(runtime.executable,GwamaWorkflowData.arguments(r,runtime.executable),root.resolve("source"),r.bounds().process(),process,()->{
                runtime.quick();if(System.nanoTime()-checked[0]>1_000_000_000L){checked[0]=System.nanoTime();ScenicWorkflowProcess.footprint(fixed,r.bounds().process());}
            });}finally{writeJson(root.resolve("source/PROCESS.json"),process);}
            if(exit!=0)throw new IOException("Original GWAMA failed, exit "+exit+"; inspect all original traces; no result admitted");runtime.full();
            GwamaWorkflowRuntime.same(inputs,GwamaWorkflowData.inputPins(root,r),"Complete captured GWAMA input set changed during execution");
            writeJson(root.resolve("SOURCE-EXECUTION.json"),Map.of("schema_version",1,"status","COMPLETE_ORIGINAL_GWAMA_COHORT","profile",GwamaWorkflowRuntime.PROFILE,"system",runtime.system,"binary",runtime.binary,"cohorts",r.cohorts().size(),"edition","2.2.2","original_source_patched",false,"author_recipe_reproduced",false));
            GwamaWorkflowAudit.audit(root,r,true);if(previous!=null)compare(previous,root);
            if(!producer().equals(producer))throw new IOException("Producing JAR changed during complete GWAMA execution/audit");
            writeJson(root.resolve("CANDIDATE.json"),Map.of("schema_version",1,"status",STATUS,"profile",GwamaWorkflowRuntime.PROFILE,"producer",producer,"files",inventory(root,r),"native_verify_reexecutes_original",false,"author_recipe_reproduced",false,"whole_goal_complete",false));
            verify(root,"CANDIDATE.json");Files.move(root.resolve("CANDIDATE.json"),root.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            emit(out,"Complete original GWAMA cohort and native audit passed: "+root+"\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof GwamaWorkflowData.Unavailable||failure instanceof AccessDeniedException?3:2;emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{if(Files.exists(root.resolve("COMPLETED.json")))Files.move(root.resolve("COMPLETED.json"),root.resolve("COMPLETED-UNADMITTED.json"));writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));Files.writeString(root.resolve("WARNINGS.md"),"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);}catch(IOException extra){emit(err,"Preserve this failed attempt; diagnostics could not all be written: "+extra);}return code;
        }
    }
    private static Pin producer()throws Exception {Path file=Path.of(GwamaToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(file))throw new GwamaWorkflowData.Unavailable("Use the assembled producing project JAR for original execution and native saved verification");return pin(file,1_000_000_000,()->{});}
    private static Map<String,Object> inventory(Path root,GwamaWorkflowData.Request r)throws IOException {
        var b=r.bounds();var entries=new TreeMap<>(tree(root,b.files(),b.outputBytes(),b.memberBytes(),()->{}));entries.remove("CANDIDATE.json");entries.remove("COMPLETED.json");var files=new TreeMap<String,Object>();
        for(var e:entries.entrySet()){if(!e.getValue().kind().equals("file"))throw new IOException("Original GWAMA captures require self-contained regular files");files.put(e.getKey(),Map.of("bytes",e.getValue().pin().bytes(),"sha256",e.getValue().pin().sha256()));}return files;
    }
    static void verify(Path root,String marker)throws Exception {
        directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed original attempt admits no result");var value=object(json(root.resolve(marker),33_554_432));keys(value,"schema_version","status","profile","producer","files","native_verify_reexecutes_original","author_recipe_reproduced","whole_goal_complete");integer(value.get("schema_version"),1,1);
        if(!STATUS.equals(value.get("status"))||!GwamaWorkflowRuntime.PROFILE.equals(value.get("profile"))||!Boolean.FALSE.equals(value.get("native_verify_reexecutes_original"))||!Boolean.FALSE.equals(value.get("author_recipe_reproduced"))||!Boolean.FALSE.equals(value.get("whole_goal_complete")))throw new IOException("Saved original GWAMA scope differs");
        if(!producer().equals(fingerprint(value.get("producer"),1_000_000_000)))throw new IOException("Use the identical producing JAR for native saved verification");
        var r=GwamaWorkflowData.saved(root);GwamaWorkflowRuntime.same(value.get("files"),inventory(root,r),"Complete original GWAMA capture differs");
        if(!utf8(bytes(root.resolve("WARNINGS.md"),1_048_576)).contains(ACTION))throw new IOException("Prominent GWAMA warning/recovery text differs");GwamaWorkflowAudit.audit(root,r,false);
    }
    private static void compare(Path before,Path after)throws IOException {
        var names=new ArrayList<String>();for(String name:GwamaWorkflowAudit.ORIGINAL_FILES)names.add("source/worker/"+name);names.addAll(List.of("native/input-census.json","native/contributions.jsonl","native/diagnostics.jsonl","native/variants.jsonl","native/SUMMARY.json"));
        for(String name:names)if(Files.mismatch(before.resolve(name),after.resolve(name))!=-1)throw new IOException("Fresh complete original GWAMA replay differs: "+name+"; no replay admitted");
        writeJson(after.resolve("REPLAY-COMPARISON.json"),Map.of("status","PASS_FRESH_COMPLETE_ORIGINAL_GWAMA_REPLAY","source_reexecuted",true,"complete_files_compared",names,"comparison","Every original trace and native table byte; no normalization, tolerance, sampling or omitted cohort","author_recipe_reproduced",false));
    }
    private static void emit(PrintStream out,String value){out.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
}
