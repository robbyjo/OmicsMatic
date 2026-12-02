/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit original GCTB205 R-eigen execution and portable complete Java audit. */
public final class GctbToolsCli {
    private GctbToolsCli() { }
    static final String STATUS="COMPLETE_SCOPED_ORIGINAL_GCTB205_R_EIGEN";
    static final String ACTION="Check exit status, COMPLETED.json, WARNINGS.md, FAILURE.json, source/PROCESS.json and both original source/worker logs. SKIP3/exit3 means skip the dependent analysis: provide the exact permitted native Linux executable/libraries and complete supported input profile separately, then retry NEW paths. FAIL2/exit2 means no result admitted: fix the data, integrity, capacity, process or numerical cause and retry NEW paths. Original GCTB can return exit0 after a scientific error; exit0 alone never admits a result. Only single-chain R-eigen with default original priors, scaled genotypes and a complete one-to-one LD/effective-summary population is qualified. RC, S, sparse, prior overrides, explicit robust and restarted chains remain pending; no fallback or model/input truncation. This command never downloads, installs or imputes. Missing low-rank summary rows require an explicit permitted original --impute-summary operation where scientifically appropriate; retain both original and effective summary files. An optional original_gwas_summary is retained provenance only; this workflow does not authenticate its preparation or relationship to effective data. All raw identifiers, values, atof conversions and original printed tokens remain visible; no repairs. Native verification recomputes complete sparse float posterior moments and all final SNP fields within original decimal precision; parameter/LD tables are complete finite/shape checks, not an independent Bayesian fit, LD decomposition, convergence assessment or biological validation. Sparse omission cannot recover dense signed-zero bits. Retain actual study inputs, the identical producing JAR and permitted runtime/binding. --verify is portable and does not execute or authenticate C++; --replay-original executes a fresh complete original chain and compares every scientific output byte, excluding only date/time-bearing stdout/stderr. Binary/library hashes establish saved integrity, not build authenticity, source-to-binary equivalence or CPU/kernel identity. Owned root/observed children and periodic file/wall limits are monitored; native prlimit provides a per-process address-space cap and taskset restricts affinity, not aggregate job containment. Keep local WSL disabled. Historical author recipes, whole GCTB family and full 250-paper goal remain incomplete.";
    static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --export-preparation NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --bind-runtime ORIGINAL_EXECUTABLE --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --request REQUEST.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --verify SAVED\njava -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --replay-original SAVED --runtime BINDING.json --out NEW";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path root=null;boolean created=false;
        try{
            if(args.length==1&&args[0].equals("--help")){emit(out,HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]).toAbsolutePath().normalize(),"COMPLETED.json");emit(out,"PASS complete native GCTB R-eigen audit; original C++ not reexecuted.\n"+ACTION);return 0;}
            boolean export=args.length==2&&args[0].equals("--export-preparation"),bind=args.length==4&&args[0].equals("--bind-runtime")&&args[2].equals("--out"),
                analyse=args.length==4&&args[0].equals("--request")&&args[2].equals("--out"),replay=args.length==6&&args[0].equals("--replay-original")&&args[2].equals("--runtime")&&args[4].equals("--out");
            if(!export&&!bind&&!analyse&&!replay)throw new IOException(HELP);
            root=Path.of(args[args.length-1]).toAbsolutePath().normalize();directory(root.getParent());
            if(root.getFileSystem().supportedFileAttributeViews().contains("posix"))Files.createDirectory(root,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------")));else Files.createDirectory(root);
            created=true;
            Files.writeString(root.resolve("WARNINGS.md"),"# GCTB warnings and required actions\n\n**Require a completion marker and identical-JAR verification before using results.**\n\n- **SKIP3 / exit 3:** dependent analysis skipped; separately supply the exact permitted prerequisites or supported complete profile and retry NEW output.\n- **FAIL2 / exit 2:** no result admitted; inspect the original scientific error, integrity/capacity/process failure and retry NEW output after resolving the cause.\n- **Original exit0 is insufficient:** known original controls returned exit0 after negative residual variance or zero SNP effects.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(export){GctbWorkflowRuntime.export(root);writeJson(root.resolve("PREPARATION-EXPORTED.json"),Map.of("installation_performed",false,"analysis_executed",false));emit(out,"Preparation source lock/notes exported.\n"+ACTION);return 0;}
            if(bind){GctbWorkflowRuntime.bind(Path.of(args[1]),root);writeJson(root.resolve("BINDING-COMPLETED.json"),Map.of("binding",pin(root.resolve("runtime-binding.json"),8_388_608,()->{}),"analysis_executed",false));emit(out,"Exact original executable/library binding complete.\n"+ACTION);return 0;}
            Path previous=null;
            if(replay){previous=Path.of(args[1]).toAbsolutePath().normalize();verify(previous,"COMPLETED.json");writeJson(root.resolve("request.json"),GctbWorkflowData.replayRequest(previous,Path.of(args[3]).toAbsolutePath().normalize()));}
            else GctbWorkflowData.copy(Path.of(args[1]).toAbsolutePath().normalize(),root.resolve("request.json"),4_194_304);
            var r=GctbWorkflowData.request(root.resolve("request.json"));var runtime=new GctbWorkflowRuntime.Context(r.runtime());Pin producer=producer();
            GctbWorkflowData.copy(r.runtime(),root.resolve("runtime-binding.json"),8_388_608);GctbWorkflowData.capture(r,root);GctbWorkflowAudit.preflight(root,r);
            Files.createDirectory(root.resolve("source"));Files.createDirectory(root.resolve("source/worker"));var process=new LinkedHashMap<String,Object>();Path fixed=root;long[] checked={0};int exit;
            try{exit=GctbWorkflowRuntime.execute(GctbWorkflowRuntime.constrainedCommand(runtime,GctbWorkflowData.arguments(r),r.threads(),r.limits().memory()),r.threads(),root.resolve("source"),r.limits().process(),process,()->{
                runtime.quick();if(System.nanoTime()-checked[0]>1_000_000_000L){checked[0]=System.nanoTime();ScenicWorkflowProcess.footprint(fixed,r.limits().process());}
            });}finally{writeJson(root.resolve("source/PROCESS.json"),process);}
            if(exit!=0)throw new IOException("Original GCTB process exit "+exit+"; preserve both original logs; no result admitted");runtime.full();
            GctbWorkflowData.inputsUnchanged(root,r);GctbWorkflowAudit.audit(root,r,true);if(previous!=null)compare(previous,root,r);
            if(!producer().equals(producer))throw new IOException("Producing JAR changed during complete execution/audit");
            writeJson(root.resolve("CANDIDATE.json"),Map.of("schema_version",1,"status",STATUS,"profile",GctbWorkflowRuntime.PROFILE,"producer",producer,"files",inventory(root,r),"native_verify_reexecutes_original",false,"author_recipe_reproduced",false,"whole_goal_complete",false));
            verify(root,"CANDIDATE.json");Files.move(root.resolve("CANDIDATE.json"),root.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            emit(out,"PASS complete original GCTB R-eigen chain and native audit: "+root+"\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof GctbWorkflowRuntime.Unavailable||failure instanceof AccessDeniedException?3:2;emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{if(Files.exists(root.resolve("COMPLETED.json")))Files.move(root.resolve("COMPLETED.json"),root.resolve("COMPLETED-UNADMITTED.json"));writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));Files.writeString(root.resolve("WARNINGS.md"),"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);}catch(IOException extra){emit(err,"Failed attempt retained; diagnostics incomplete: "+extra);}return code;
        }
    }
    private static Pin producer()throws Exception {Path file=Path.of(GctbToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(file))throw new GctbWorkflowRuntime.Unavailable("Use the assembled identical producing project JAR for execution and saved verification");return pin(file,1_000_000_000,()->{});}
    private static Map<String,Object> inventory(Path root,GctbWorkflowData.Request r)throws IOException {
        var b=r.limits();var entries=new TreeMap<>(tree(root,(int)b.files(),b.total(),b.member(),()->{}));entries.remove("CANDIDATE.json");entries.remove("COMPLETED.json");var files=new TreeMap<String,Object>();
        for(var e:entries.entrySet()){if(!e.getValue().kind().equals("file"))throw new IOException("Self-contained regular files required");files.put(e.getKey(),Map.of("bytes",e.getValue().pin().bytes(),"sha256",e.getValue().pin().sha256()));}return files;
    }
    static void verify(Path root,String marker)throws Exception {
        directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed original attempt admits no result");var v=object(json(root.resolve(marker),67_108_864));keys(v,"schema_version","status","profile","producer","files","native_verify_reexecutes_original","author_recipe_reproduced","whole_goal_complete");integer(v.get("schema_version"),1,1);
        if(!STATUS.equals(v.get("status"))||!GctbWorkflowRuntime.PROFILE.equals(v.get("profile"))||!Boolean.FALSE.equals(v.get("native_verify_reexecutes_original"))||!Boolean.FALSE.equals(v.get("author_recipe_reproduced"))||!Boolean.FALSE.equals(v.get("whole_goal_complete")))throw new IOException("Saved workflow scope differs");
        if(!producer().equals(GctbWorkflowRuntime.fingerprint(v.get("producer"))))throw new IOException("Use the identical producing JAR for saved verification");
        var r=GctbWorkflowData.saved(root);GctbWorkflowRuntime.binding(root.resolve("runtime-binding.json"),false);GctbWorkflowRuntime.same(v.get("files"),inventory(root,r),"Complete saved GCTB capture differs");
        requireWarning(root);var process=object(json(root.resolve("source/PROCESS.json"),8_388_608));integer(process.get("process_exit_code"),0,0);GctbWorkflowAudit.audit(root,r,false);
    }
    private static void requireWarning(Path root)throws IOException {if(!utf8(bytes(root.resolve("WARNINGS.md"),1_048_576)).contains(ACTION))throw new IOException("Prominent GCTB warnings/recovery text differs");}
    private static void compare(Path before,Path after,GctbWorkflowData.Request r)throws IOException {
        var names=new ArrayList<String>();Path worker=after.resolve("source/worker");
        try(var files=Files.walk(worker)){for(Path f:files.filter(p->Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)).sorted().toList()){
            String name=worker.relativize(f).toString().replace('\\','/');if(!name.equals("stdout.log")&&!name.equals("stderr.log"))names.add("source/worker/"+name);
        }}
        names.addAll(List.of("native/summary.jsonl","native/variants.jsonl","native/SUMMARY.json"));
        for(String name:names)if(Files.mismatch(before.resolve(name),after.resolve(name))!=-1)throw new IOException("Fresh complete original replay differs: "+name+"; no replay result admitted");
        writeJson(after.resolve("REPLAY-COMPARISON.json"),Map.of("status","PASS_FRESH_COMPLETE_ORIGINAL_R_EIGEN_REPLAY","source_reexecuted",true,"complete_files_compared",names,"comparison","Every scientific output and native row byte; only original date/time-bearing stdout/stderr excluded, both retained and audited","author_recipe_reproduced",false));
    }
    private static void emit(PrintStream out,String value){out.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
}
