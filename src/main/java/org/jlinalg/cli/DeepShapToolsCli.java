/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original genomic DeepExplainer, native complete preparation/projection and explicit fresh replay. */
public final class DeepShapToolsCli {
    private DeepShapToolsCli() { }
    static final String STATUS="COMPLETE_SCOPED_ORIGINAL_GENOMIC_DEEP_SHAP_AND_NATIVE_MEAN";
    static final String ACTION="Read WARNINGS.md, FAILURE.json, source/SOURCE-FAILURE.json, PROCESS.json and worker/stderr.log. SKIP3/exit3: exact permitted runtime/input or supported operation is unavailable; skip dependent assessment, separately provide the pinned prerequisites and retry NEW paths. FAIL2/exit2: invalid data, integrity, whole-population capacity, process, interruption or numerical failure; no completed prefix, diagnose before a NEW output. Every supplied sequence/base/model/output and100 dinucleotide references remains. Native RandomState is reset per sequence and repeats original single-shuffle calls; N is explicitly an all-zero channel vector, with unknown bases counted. Literal full FASTA headers and duplicate labels remain by position. The explicit source profile uses the MIT genomic SHAP fork29d2ff, Python3.7, TensorFlow1.14 CPU, Keras2.2.4 and original inference-phase float32 models. No fitting, trimming, repair, automatic target/background/model selection, probability/logit conversion or causal claim. P067 ten-fold and P138 six-result averaging require complete declared populations; settings do not establish author input membership or an unreported historical fork commit. Native saved --verify recomputes references, projection and means from captured original neural outputs, without rerunning TensorFlow. Use --replay-original for a fresh complete original neural execution and exact numeric-file comparison. This original fork applies no additivity gate; inspect every per-sequence background and reported residual before downstream use. Retain the producing JAR, original inputs and permitted runtime with actual study results. Native verification requires the identical producing JAR. Commands never install or download. Bindings cover declared prefix/fork files except bytecode; host libraries, CPU and authenticity are outside the fingerprint. Process limits are periodic wall/workspace/file checks over the owned process and observed children, not OS RAM/CPU quotas or a guarantee about escaped children. Keep local WSL disabled.";
    static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --bind-runtime PYTHON --fork-source ORIGINAL_FORK --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --request REQUEST.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --verify SAVED\njava -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --replay-original SAVED --runtime BINDING.json --out NEW\njava -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --export-preparation NEW";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        try {
            if(args.length==1&&args[0].equals("--help")){emit(out,HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]).toAbsolutePath().normalize(),"COMPLETED.json");emit(out,"Complete native genomic preparation/projection/mean replay passed. Original neural source was not reexecuted.\n"+ACTION);return 0;}
            boolean bind=args.length==6&&args[0].equals("--bind-runtime")&&args[2].equals("--fork-source")&&args[4].equals("--out");
            boolean replay=args.length==6&&args[0].equals("--replay-original")&&args[2].equals("--runtime")&&args[4].equals("--out");
            boolean analyse=args.length==4&&args[0].equals("--request")&&args[2].equals("--out");
            boolean export=args.length==2&&args[0].equals("--export-preparation");
            if(!bind&&!replay&&!analyse&&!export)throw new IOException(HELP);
            owned=Path.of(args[args.length-1]).toAbsolutePath().normalize();directory(owned.getParent());Files.createDirectory(owned);created=true;Files.writeString(owned.resolve("WARNINGS.md"),"# Genomic Deep SHAP warnings and required actions\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            if(export){var sources=DeepShapRuntime.resources(owned);writeJson(owned.resolve("PREPARATION-EXPORTED.json"),Map.of("files",sources,"installation_performed",false,"analysis_executed",false));emit(out,"Pinned preparation sources and licences exported; no install or analysis.\n"+ACTION);return 0;}
            if(bind){DeepShapRuntime.bind(Path.of(args[1]),Path.of(args[3]),owned);writeJson(owned.resolve("BINDING-COMPLETED.json"),Map.of("binding",pin(owned.resolve("runtime-binding.json"),33_554_432,()->{}),"analysis_executed",false));emit(out,"Original genomic runtime binding complete: "+owned+"\n"+ACTION);return 0;}
            Path previous=null;
            if(replay){previous=Path.of(args[1]).toAbsolutePath().normalize();verify(previous,"COMPLETED.json");var effective=DeepShapData.replayRequest(previous,Path.of(args[3]).toAbsolutePath().normalize());writeJson(owned.resolve("request.json"),effective);writeJson(owned.resolve("REPLAY-INPUT.json"),Map.of("previous_completion",pin(previous.resolve("COMPLETED.json"),33_554_432,()->{}),"previous_request",pin(previous.resolve("request.json"),4_194_304,()->{})));}
            else DeepShapData.copy(Path.of(args[1]).toAbsolutePath().normalize(),owned.resolve("request.json"),4_194_304);
            var request=DeepShapData.request(owned.resolve("request.json"));DeepShapData.copy(request.runtime(),owned.resolve("runtime-binding.json"),33_554_432);
            var runtime=new DeepShapRuntime.Context(owned.resolve("runtime-binding.json"));Pin producer=producer();
            var sequences=DeepShapData.capture(request,owned);Files.createDirectory(owned.resolve("worker"));Files.createDirectory(owned.resolve("source"));DeepShapRuntime.resources(owned.resolve("worker"));
            writeJson(owned.resolve("worker-request.json"),DeepShapData.workerRequest(request,owned,runtime.fork,sequences));var before=inputs(owned,request);var process=new LinkedHashMap<String,Object>();int exit;
            try{exit=DeepShapRuntime.execute(runtime.python,owned,"run",owned.resolve("worker-request.json"),request.bounds().process(),process,runtime::quick);}
            finally{writeJson(owned.resolve("PROCESS.json"),process);}
            if(exit==3)throw new DeepShapData.Unavailable("Original genomic model/runtime operation was skipped; inspect source/SOURCE-FAILURE.json and worker/stderr.log");if(exit!=0)throw new IOException("Original genomic Deep SHAP failed, exit "+exit+"; inspect source failure and stderr");
            runtime.full();DeepShapRuntime.same(before,inputs(owned,request),"Captured original inputs or owned source changed during neural execution");DeepShapNativeAudit.audit(owned,request,true);
            if(previous!=null)compareReplay(previous,owned,request.models().size());
            if(!producer().equals(producer))throw new IOException("Producing JAR changed during complete genomic analysis");
            var completion=new LinkedHashMap<String,Object>();completion.put("schema_version",1);completion.put("status",STATUS);completion.put("profile",DeepShapRuntime.PROFILE);completion.put("producer",producer);completion.put("files",inventory(owned,request));completion.put("native_verify_reexecutes_neural_source",false);completion.put("whole_shap_package_admitted",false);completion.put("author_recipe_reproduced",false);completion.put("new_family_credit",0);
            writeJson(owned.resolve("CANDIDATE.json"),completion);verify(owned,"CANDIDATE.json");Files.move(owned.resolve("CANDIDATE.json"),owned.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            emit(out,"Complete original genomic Deep SHAP and native projection/mean passed: "+owned+"\n"+ACTION);return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure){int code=failure instanceof DeepShapData.Unavailable?3:2;emit(err,(code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{if(Files.exists(owned.resolve("COMPLETED.json")))Files.move(owned.resolve("COMPLETED.json"),owned.resolve("COMPLETED-UNADMITTED.json"));writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));Files.writeString(owned.resolve("WARNINGS.md"),"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);}catch(IOException extra){emit(err,"Retain failed attempt; diagnostics could not all be written: "+extra);}return code;
        }
    }
    private static Pin producer()throws Exception {Path file=Path.of(DeepShapToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(file))throw new DeepShapData.Unavailable("Use the assembled producing project JAR for this original workflow and its saved verification");return pin(file,1_000_000_000,()->{});}
    private static Map<String,Pin> inputs(Path root,DeepShapData.Request request)throws IOException {
        var result=new TreeMap<String,Pin>();for(String name:List.of("request.json","runtime-binding.json","worker-request.json"))result.put(name,pin(root.resolve(name),33_554_432,()->{}));
        try(var paths=Files.walk(root.resolve("inputs"))){for(Path file:paths.filter(Files::isRegularFile).toList())result.put(root.relativize(file).toString().replace('\\','/'),pin(file,request.bounds().memberBytes(),()->{}));}
        for(String name:DeepShapRuntime.RESOURCES)result.put("worker/"+name,pin(root.resolve("worker/"+name),1_048_576,()->{}));return result;
    }
    private static Map<String,Object> inventory(Path root,DeepShapData.Request request)throws IOException {
        var b=request.bounds();var entries=new TreeMap<>(tree(root,b.files(),b.captureBytes(),b.memberBytes(),()->{}));for(String name:List.of("COMPLETED.json","CANDIDATE.json"))entries.remove(name);
        var result=new TreeMap<String,Object>();for(var entry:entries.entrySet()){if(!entry.getValue().kind().equals("file"))throw new IOException("Portable original genomic captures require self-contained regular files; no source/capture links");result.put(entry.getKey(),Map.of("bytes",entry.getValue().pin().bytes(),"sha256",entry.getValue().pin().sha256()));}return result;
    }
    static void verify(Path root,String marker)throws Exception {
        directory(root);if(Files.exists(root.resolve("FAILURE.json")))throw new IOException("Failed original genomic attempt admits no result");var complete=object(json(root.resolve(marker),33_554_432));keys(complete,"schema_version","status","profile","producer","files","native_verify_reexecutes_neural_source","whole_shap_package_admitted","author_recipe_reproduced","new_family_credit");integer(complete.get("schema_version"),1,1);
        if(!STATUS.equals(complete.get("status"))||!DeepShapRuntime.PROFILE.equals(complete.get("profile"))||!Boolean.FALSE.equals(complete.get("native_verify_reexecutes_neural_source"))||!Boolean.FALSE.equals(complete.get("whole_shap_package_admitted"))||!Boolean.FALSE.equals(complete.get("author_recipe_reproduced"))||integer(complete.get("new_family_credit"),0,0)!=0)throw new IOException("Saved original genomic scope differs");
        if(!producer().equals(fingerprint(complete.get("producer"),1_000_000_000)))throw new IOException("Use the identical retained producing JAR for native saved genomic replay");
        var request=DeepShapData.saved(root);DeepShapRuntime.same(complete.get("files"),inventory(root,request),"Complete original genomic capture changed");
        if(!utf8(bytes(root.resolve("WARNINGS.md"),1_048_576)).contains(ACTION))throw new IOException("Prominent original genomic warning/recovery text changed");
        DeepShapNativeAudit.audit(root,request,false);
    }
    private static void compareReplay(Path before,Path after,int models)throws IOException {
        var names=new ArrayList<String>();for(int i=0;i<models;i++)for(String part:List.of("hypothetical","predictions","background-mean"))names.add("source/model-"+i+"-"+part+".f64le");
        for(String part:List.of("hypothetical-mean","contributions-mean","predictions-mean","background-mean"))names.add("native/"+part+".f64le");
        for(String name:names)if(Files.mismatch(before.resolve(name),after.resolve(name))!=-1)throw new IOException("Fresh complete original genomic replay differs: "+name+"; no replay result admitted");
        writeJson(after.resolve("REPLAY-COMPARISON.json"),Map.of("status","PASS_FRESH_COMPLETE_ORIGINAL_GENOMIC_REPLAY","complete_numeric_files_compared",names,"comparison","Every FP64 byte; no tolerance, sampling, truncation or normalization","source_reexecuted",true,"author_recipe_reproduced",false));
    }
    private static void emit(PrintStream out,String text){out.writeBytes((text+"\n").getBytes(StandardCharsets.UTF_8));}
}
