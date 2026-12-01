/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original Cluster-Buster grouped scanning, portable native audit and fresh source replay. */
public final class ClusterBusterToolsCli {
    private ClusterBusterToolsCli() { }
    static final String STATUS="COMPLETE_SCOPED_ORIGINAL_CLUSTERBUSTER_GROUP_BATCH";
    static final String ACTION="Read WARNINGS.md, FAILURE.json and every source/group-N/PROCESS.json and worker/stderr.log. Missing, forbidden or unsupported prerequisites: SKIP3/exit3; skip dependent assessment and separately provide the permitted exact executable/build record, then bind it. Invalid data, integrity, whole-population capacity, process, interruption or numerical failure: FAIL2/exit2; no completed prefix; diagnose and retry NEW paths. No command installs or downloads during binding/analysis. Preparation is separate. All declared groups, matrices and sequences are retained; no sampling or automatic top-cluster selection. Source output formats0–5 and explicit original options are supported. Original ASCII/text-mode input rules, first-word identifiers, duplicate source names, unknown letters, lowercase masking, no-hit omissions, source ordering and printed three-significant-digit scores remain. Ranking sequence numbers are zero-based; BED sequence numbers are one-based. Native positional identities do not rename or collapse source identifiers, fill missing scores with zero or infer unrounded HMM scores. Native --verify recomputes input censuses and every derived table from captured original output; it does not reexecute the original HMM or authenticate captured source output. Use --replay-original for full original reexecution and byte comparison. Missing/ambiguous author versions, motif grouping, tissue/region membership, cisTarget enrichment, TF-MoDISco pattern discovery, hit merging and random-score threshold conventions remain separate; P065 reports -c0 -m3, while P047/P061 scanner options are unreported. Retain the identical producing JAR, permitted executable/binding and actual study inputs. The binary/build fingerprint covers integrity, not source-build authenticity, host libraries or CPU. Process limits are periodic workspace/member/file checks and a wall limit over the original batch, not OS RAM/CPU quotas or guaranteed containment of escaped children. Whole native tables require each original output file below2GiB and adequate Java heap; larger output is a capacity failure, never a truncated result. Keep local WSL disabled.";
    static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --export-preparation NEW\njava -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --bind-runtime ORIGINAL_EXECUTABLE --build-record BUILD.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --request REQUEST.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --verify SAVED\njava -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --replay-original SAVED --runtime BINDING.json --out NEW";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path root=null;boolean created=false;
        try{
            if(args.length==1&&args[0].equals("--help")){emit(out,HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]).toAbsolutePath().normalize(),"COMPLETED.json");emit(out,"Native complete input/table verification passed; original HMM was not reexecuted.\n"+ACTION);return 0;}
            boolean export=args.length==2&&args[0].equals("--export-preparation");
            boolean bind=args.length==6&&args[0].equals("--bind-runtime")&&args[2].equals("--build-record")&&args[4].equals("--out");
            boolean analyse=args.length==4&&args[0].equals("--request")&&args[2].equals("--out");
            boolean replay=args.length==6&&args[0].equals("--replay-original")&&args[2].equals("--runtime")&&args[4].equals("--out");
            if(!export&&!bind&&!analyse&&!replay)throw new IOException(HELP);
            root=Path.of(args[args.length-1]).toAbsolutePath().normalize();directory(root.getParent());Files.createDirectory(root);created=true;
            Files.writeString(root.resolve("WARNINGS.md"),"# Cluster-Buster warnings and required actions\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(export){ClusterBusterRuntime.export(root);writeJson(root.resolve("PREPARATION-EXPORTED.json"),Map.of("installation_performed",false,"analysis_executed",false,"resources",ClusterBusterRuntime.RESOURCES));emit(out,"Original source preparation helper/lock exported; no install or analysis.\n"+ACTION);return 0;}
            if(bind){ClusterBusterRuntime.bind(Path.of(args[1]),Path.of(args[3]),root);writeJson(root.resolve("BINDING-COMPLETED.json"),Map.of("binding",pin(root.resolve("runtime-binding.json"),8_388_608,()->{}),"analysis_executed",false));emit(out,"Original Cluster-Buster binding complete.\n"+ACTION);return 0;}
            Path previous=null;
            if(replay){previous=Path.of(args[1]).toAbsolutePath().normalize();verify(previous,"COMPLETED.json");writeJson(root.resolve("request.json"),ClusterBusterData.replayRequest(previous,Path.of(args[3]).toAbsolutePath().normalize()));}
            else ClusterBusterData.copy(Path.of(args[1]).toAbsolutePath().normalize(),root.resolve("request.json"),4_194_304);
            var r=ClusterBusterData.request(root.resolve("request.json"));var runtime=new ClusterBusterRuntime.Context(r.runtime());Pin producer=producer();
            ClusterBusterData.copy(r.runtime(),root.resolve("runtime-binding.json"),8_388_608);var originalInputs=ClusterBusterData.capture(r,root);
            ClusterBusterAudit.preflight(root,r,runtime.system);Files.createDirectory(root.resolve("source"));
            long start=System.nanoTime(),deadline=Math.addExact(start,TimeUnit.SECONDS.toNanos(r.bounds().timeout()));Path fixed=root;long[] checked={0};
            for(int i=0;i<r.groups().size();i++){
                Path group=root.resolve("source/group-"+i);Files.createDirectory(group);Files.createDirectory(group.resolve("worker"));var process=new LinkedHashMap<String,Object>();int exit;
                long remaining=deadline-System.nanoTime();if(remaining<=0)throw new IOException("Complete original Cluster-Buster batch timed out; no group prefix admitted");
                long seconds=Math.max(1,TimeUnit.NANOSECONDS.toSeconds(remaining)+1);
                try{exit=ClusterBusterRuntime.execute(runtime.executable,ClusterBusterData.arguments(r,i,runtime.executable),group,r.bounds().process(seconds),process,()->{
                    runtime.quick();if(System.nanoTime()>deadline)throw new IOException("Complete original Cluster-Buster batch timed out; no group prefix admitted");
                    if(System.nanoTime()-checked[0]>1_000_000_000L){checked[0]=System.nanoTime();ScenicWorkflowProcess.footprint(fixed,r.bounds().process(seconds));}
                });}finally{writeJson(group.resolve("PROCESS.json"),process);}
                if(exit!=0)throw new IOException("Original Cluster-Buster failed in group "+i+", exit "+exit+"; inspect its original stderr");
            }
            ScenicWorkflowProcess.footprint(root,r.bounds().process(r.bounds().timeout()));
            runtime.full();ClusterBusterRuntime.same(originalInputs,ClusterBusterData.inputPins(root,r),"Complete captured original inputs changed during source execution");
            var source=new LinkedHashMap<String,Object>();source.put("status","COMPLETE_ORIGINAL_CLUSTERBUSTER_BATCH");source.put("profile",ClusterBusterRuntime.PROFILE);source.put("source_system",runtime.system);source.put("source_commit",ClusterBusterRuntime.COMMIT);source.put("binary",runtime.binary);source.put("group_count",r.groups().size());source.put("sequence_count",ClusterBusterInputs.sequences(root.resolve("inputs/sequences.fa"),r.bounds(),runtime.system.equals("Windows"),Boolean.TRUE.equals(r.options().get("mask_lowercase"))).size());source.put("options",r.options());source.put("original_source_patched",false);source.put("author_recipe_reproduced",false);writeJson(root.resolve("SOURCE-EXECUTION.json"),source);
            ClusterBusterAudit.audit(root,r,true);if(previous!=null)compare(previous,root,r.groups().size());
            if(!producer().equals(producer))throw new IOException("Producing project JAR changed during original scanner execution");
            writeJson(root.resolve("CANDIDATE.json"),Map.of("schema_version",1,"status",STATUS,"profile",ClusterBusterRuntime.PROFILE,"producer",producer,"files",inventory(root,r),"native_verify_reexecutes_hmm",false,"author_recipe_reproduced",false,"whole_goal_complete",false));
            verify(root,"CANDIDATE.json");Files.move(root.resolve("CANDIDATE.json"),root.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            emit(out,"Complete original Cluster-Buster group batch and native tables passed: "+root+"\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof ClusterBusterData.Unavailable||failure instanceof AccessDeniedException?3:2;
            emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{if(Files.exists(root.resolve("COMPLETED.json")))Files.move(root.resolve("COMPLETED.json"),root.resolve("COMPLETED-UNADMITTED.json"));writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));Files.writeString(root.resolve("WARNINGS.md"),"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);}catch(IOException extra){emit(err,"Preserve failed attempt; diagnostics could not all be written: "+extra);}return code;
        }
    }
    private static Pin producer()throws Exception {Path file=Path.of(ClusterBusterToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(file))throw new ClusterBusterData.Unavailable("Use the assembled producing project JAR for original scanning and native saved verification");return pin(file,1_000_000_000,()->{});}
    private static Map<String,Object> inventory(Path root,ClusterBusterData.Request r)throws IOException {
        var b=r.bounds();var entries=new TreeMap<>(tree(root,b.files(),b.outputBytes(),b.memberBytes(),()->{}));entries.remove("CANDIDATE.json");entries.remove("COMPLETED.json");var files=new TreeMap<String,Object>();
        for(var e:entries.entrySet()){if(!e.getValue().kind().equals("file"))throw new IOException("Original scanner captures require self-contained regular files");files.put(e.getKey(),Map.of("bytes",e.getValue().pin().bytes(),"sha256",e.getValue().pin().sha256()));}return files;
    }
    static void verify(Path root,String marker)throws Exception {
        directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed original attempt admits no result");var value=object(json(root.resolve(marker),33_554_432));keys(value,"schema_version","status","profile","producer","files","native_verify_reexecutes_hmm","author_recipe_reproduced","whole_goal_complete");integer(value.get("schema_version"),1,1);
        if(!STATUS.equals(value.get("status"))||!ClusterBusterRuntime.PROFILE.equals(value.get("profile"))||!Boolean.FALSE.equals(value.get("native_verify_reexecutes_hmm"))||!Boolean.FALSE.equals(value.get("author_recipe_reproduced"))||!Boolean.FALSE.equals(value.get("whole_goal_complete")))throw new IOException("Saved original scanner scope differs");
        if(!producer().equals(fingerprint(value.get("producer"),1_000_000_000)))throw new IOException("Use the identical retained producing JAR for native saved verification");
        var r=ClusterBusterData.saved(root);ClusterBusterRuntime.same(value.get("files"),inventory(root,r),"Complete original scanner capture differs");
        if(!utf8(bytes(root.resolve("WARNINGS.md"),1_048_576)).contains(ACTION))throw new IOException("Prominent scanner warning/recovery text differs");
        ClusterBusterAudit.audit(root,r,false);
    }
    private static void compare(Path before,Path after,int groups)throws IOException {
        var names=new ArrayList<String>();for(int i=0;i<groups;i++){names.add("source/group-"+i+"/worker/stdout.log");names.add("source/group-"+i+"/worker/stderr.log");names.add("native/group-"+i+".json");}names.add("native/input-census.json");names.add("native/SUMMARY.json");
        for(String name:names)if(Files.mismatch(before.resolve(name),after.resolve(name))!=-1)throw new IOException("Fresh complete original Cluster-Buster replay differs: "+name+"; no replay admitted");
        writeJson(after.resolve("REPLAY-COMPARISON.json"),Map.of("status","PASS_FRESH_COMPLETE_ORIGINAL_CLUSTERBUSTER_REPLAY","source_reexecuted",true,"complete_files_compared",names,"comparison","Every original stdout/stderr and native table byte; no tolerance, normalization, sampling or omitted group","author_recipe_reproduced",false));
    }
    private static void emit(PrintStream out,String value){out.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
}
