/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit full-source CADD1.6 prediction, separate permitted setup and private portable evidence verification. */
public final class CaddPredictionCli {
    private CaddPredictionCli() { }
    static final String HELP="""
        cadd-prediction-tools --prepare-runtime DEFINITION.json --out NEW_DIRECTORY
        cadd-prediction-tools --prepare-reference DEFINITION.json --out NEW_DIRECTORY
        cadd-prediction-tools --request REQUEST.json --out NEW_DIRECTORY
        cadd-prediction-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        cadd-prediction-tools --replay PRIVATE_BUNDLE --request REQUEST.json --out NEW_DIRECTORY --scratch NEW_DIRECTORY

        Exact original CADD1.6 PREDICT_ALL with complete source, model and reference.
        Separate setup prepares already installed exact permitted prerequisites; analysis never installs software.
        Native portable verification uses new scratch and leaves the saved private bundle unchanged.
        Replay reruns the complete captured input with explicit separately trusted complete runtime/reference setups.
        See docs/cadd-prediction-tools.md for request schemas, source scope and required actions.
        """;
    static final String ACTION="Inspect WARNINGS.md, FAILURE.json and the retained process stderr. Missing or forbidden exact prerequisites: SKIP3, skip the dependent analysis and complete permitted setup separately. Source, integrity, numerical or capacity failures: FAIL2, no complete result. Preserve originals and failed evidence, resolve the named cause and use a NEW output; never drop inputs, rename biological identifiers, reduce the reference/model or relax comparisons. Portable verification requires the original producing JAR. No whole-paper or whole-goal completion is implied.";

    public static int run(String[] args,PrintStream out,PrintStream err){
        Path root=null;boolean owned=false;
        Runnable cancellation=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("CADD prediction interrupted; retained incomplete evidence admits no result");};
        try {
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            var options=options(args);String mode=args[0];
            Path bundle=options.containsKey("--verify")?absolute(options.get("--verify")):options.containsKey("--replay")?absolute(options.get("--replay")):null;
            root=absolute(options.get(mode.equals("--verify")?"--scratch":"--out"));directory(root.getParent());
            if(bundle!=null&&(root.startsWith(bundle)||bundle.startsWith(root)))throw new IOException("New output/scratch and immutable saved bundle must be disjoint");
            Files.createDirectory(root);owned=true;writeJson(root.resolve("INVOCATION.json"),Map.of("argv",List.of(args),"scope","Fresh owned output only; no authentication or whole-goal completion"));
            if(mode.equals("--prepare-runtime")||mode.equals("--prepare-reference")){
                Path definition=absolute(options.get(mode));Path manifest=mode.equals("--prepare-runtime")?CaddPredictionRuntime.prepare(definition,root.resolve("runtime")):CaddPredictionReference.prepare(definition,root.resolve("reference"),cancellation);
                writeJson(root.resolve("analysis-status.json"),Map.of("status","COMPLETE_EXACT_SETUP_PREPARATION_ONLY","manifest",manifest.toString(),"pin",pin(manifest,67108864,cancellation),"scientific_prediction_executed",false));
                Files.writeString(root.resolve("WARNINGS.md"),"# SETUP ONLY — NO PREDICTION RESULT\n\nPrepared manifest: "+manifest+"\n\nRuntime, complete reference and full source workflow admission remain separate. "+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
                out.println("Prepared exact setup only: "+manifest);out.println(NextflowJson.json(pin(manifest,67108864,cancellation)));
            }else if(mode.equals("--verify")){
                CaddPredictionBundle.verify(bundle,root.resolve("verification"),cancellation);
                writeJson(root.resolve("analysis-status.json"),Map.of("status","PASS_IMMUTABLE_PORTABLE_NATIVE_PREDICTION_VERIFICATION","external_linux_source_and_reference_reexecuted",false));
                Files.writeString(root.resolve("WARNINGS.md"),"# PORTABLE NATIVE VERIFICATION ONLY\n\nThe saved private bundle was preserved. Native full-input/model/output/allele checks were recomputed in this new scratch. External Linux source, runtimes and reference were not rerun. Inspect the saved bundle's WARNINGS.md for original coverage and unassessable alleles. "+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
                out.println("Verified complete saved native evidence: "+bundle);
            }else {
                if(mode.equals("--replay")){
                    CaddPredictionRuntime.linux();Path scratch=absolute(options.get("--scratch"));
                    if(scratch.startsWith(root)||root.startsWith(scratch)||scratch.startsWith(bundle)||bundle.startsWith(scratch))throw new IOException("Replay output, immutable source bundle and NEW verification scratch must be disjoint");
                    CaddPredictionBundle.verify(bundle,scratch,cancellation);CaddPredictionBundle.admitReplay(bundle,absolute(options.get("--request")),cancellation);
                    writeJson(root.resolve("replay-origin.json"),Map.of("original_seal",pin(bundle.resolve("capture-files.json"),67108864,cancellation),"native_verification",pin(scratch.resolve("COMPLETED.json"),1048576,cancellation),"entire_original_input_required",true));
                }
                var result=CaddPredictionWorkflow.execute(absolute(options.get("--request")),root,cancellation);CaddPredictionBundle.finish(root,result,cancellation);
                out.println("Completed scoped original CADD1.6 prediction with explicit allele coverage: "+root);
            }
            err.println("WARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String state=code==3?"SKIP3_DEPENDENT_PREDICTION_SKIPPED":"FAIL2_NO_COMPLETE_PREDICTION_RESULT";
            err.println(state+": "+failure+(owned?"\nWARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"):"")+"\n"+ACTION);
            if(owned)try{
                Path status=root.resolve("analysis-status.json"),warnings=root.resolve("WARNINGS.md");
                if(Files.exists(status,LinkOption.NOFOLLOW_LINKS))Files.copy(status,root.resolve("PRIOR-analysis-status.json"));
                if(Files.exists(warnings,LinkOption.NOFOLLOW_LINKS))Files.copy(warnings,root.resolve("PRIOR-WARNINGS.md"));
                var diagnostic=Map.of("status",state,"results_admitted",false,"cause",failure.toString(),"required_action",ACTION);Files.writeString(status,NextflowJson.json(diagnostic)+'\n',StandardCharsets.UTF_8);writeJson(root.resolve("FAILURE.json"),diagnostic);
                Files.writeString(warnings,"# "+state+"\n\nCAUSE: "+failure+"\n\nREQUIRED ACTION: "+ACTION+"\n",StandardCharsets.UTF_8);
                try(var trace=new PrintWriter(Files.newBufferedWriter(root.resolve("failure-stack.txt"),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW))){failure.printStackTrace(trace);}
            }catch(IOException diagnostic){err.println("Failure diagnostics could not be completed: "+diagnostic+". Retain the owned output directory: "+root);}
            return code;
        }
    }
    private static Path absolute(String value)throws IOException {if(value==null||value.isBlank())throw new IOException("Explicit input/output path required");return Path.of(value).toAbsolutePath().normalize();}
    private static Map<String,String> options(String[] args)throws IOException {
        if(args.length<2||args.length%2!=0)throw new IOException(HELP);var result=new LinkedHashMap<String,String>();
        for(int i=0;i<args.length;i+=2)if(!args[i].startsWith("--")||result.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Repeated or invalid CADD prediction option\n"+HELP);
        Set<String> expected=switch(args[0]){
            case "--prepare-runtime","--prepare-reference","--request"->Set.of(args[0],"--out");
            case "--verify"->Set.of("--verify","--scratch");
            case "--replay"->Set.of("--replay","--request","--out","--scratch");
            default->throw new IOException(HELP);
        };
        if(!result.keySet().equals(expected))throw new IOException("Use exactly one complete CADD prediction command, with every required option\n"+HELP);return result;
    }
}
