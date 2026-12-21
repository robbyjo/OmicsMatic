/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original STARsolo source workflow and portable native complete-read/count audits. */
public final class StarSoloToolsCli {
    private StarSoloToolsCli() { }
    static final String HELP="""
        starsolo-tools emptydrops --raw RAW_DIRECTORY --out NEW_DIRECTORY [--parameters CSV] [--mode full|standalone]
        Java STARsolo EmptyDrops_CR on unfiltered gene-by-barcode integer counts.
        Default full includes every nonempty barcode. Standalone mimics the STAR loader omission.
        Use the ten STAR parameters in order or omit for defaults. Check summary.tsv and WARNINGS.md.
        See docs/literature/starsolo-emptydrops.md.

        starsolo-tools --request REQUEST.json --out NEW_DIRECTORY
        starsolo-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        starsolo-tools --replay PRIVATE_BUNDLE --request REQUEST.json --out NEW_DIRECTORY --scratch NEW_DIRECTORY

        Explicit original STAR2.7.11b Linux x86_64 CB_UMI_Simple workflow.
        Complete literal FASTQ/whitelist/VCF/junction inputs, full original annotated index,
        original cell calling/deduplication and native audits of every source matrix.
        --verify recomputes native evidence in NEW scratch without rerunning Linux source.
        --replay requires exactly unchanged complete inputs/settings and executes the source afresh.
        See docs/starsolo-tools.md for prerequisites, request fields, source quirks and required actions.
        """;
    static final String ACTION="Inspect WARNINGS.md, FAILURE.json, input-audit, native-audit and complete original source logs. Missing/forbidden exact prerequisites: SKIP3, dependent analysis skipped; supply the permitted exact prerequisite separately. Invalid input, source, integrity, numeric or capacity failure: FAIL2, no complete result admitted. Preserve original inputs, source outputs and failed evidence; resolve the named cause and use a NEW output. Never rename identifiers, drop reads, reduce the index, edit golden results or force cell cardinality to obtain a pass. Portable native verification requires the exact producing JAR. Fresh replay requires the complete original bytes and unchanged scientific settings.";
    public static void main(String[] args){int code=run(args,System.out,System.err);if(code!=0)System.exit(code);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        if(args.length>0 && args[0].equals("emptydrops")) return StarSoloEmptyDrops.run(args,out,err);
        Path root=null;boolean owned=false;Runnable cancellation=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("STARsolo interrupted; no incomplete result admitted");};
        try {
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}var options=options(args);String mode=args[0];
            Path bundle=mode.equals("--request")?null:absolute(options.get(mode));root=absolute(options.get(mode.equals("--verify")?"--scratch":"--out"));directory(root.getParent());
            if(bundle!=null&&(root.startsWith(bundle)||bundle.startsWith(root)))throw new IOException("New output/scratch must be disjoint from immutable saved bundle");
            Files.createDirectory(root);owned=true;writeJson(root.resolve("INVOCATION.json"),Map.of("argv",List.of(args),"whole_goal_complete",false));
            if(mode.equals("--verify")){
                StarSoloBundle.verify(bundle,root.resolve("verification"),cancellation);writeJson(root.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_STARsolo_VERIFICATION","original_linux_source_reexecuted",false));
                Files.writeString(root.resolve("WARNINGS.md"),"# NATIVE VERIFICATION ONLY\n\nThe saved private bundle was left unchanged. Whole input/whitelist/matrix/index-metadata/SAM checks were recomputed; original Linux source and full external index were not rerun. "+ACTION+'\n',StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            }else {
                if(mode.equals("--replay")){
                    StarSoloWorkflow.linux();Path scratch=absolute(options.get("--scratch"));directory(scratch.getParent());if(scratch.startsWith(root)||root.startsWith(scratch)||scratch.startsWith(bundle)||bundle.startsWith(scratch))throw new IOException("Replay, immutable bundle and NEW verification scratch must be disjoint");
                    StarSoloBundle.verify(bundle,scratch,cancellation);StarSoloBundle.admitReplay(bundle,absolute(options.get("--request")),cancellation);writeJson(root.resolve("replay-origin.json"),Map.of("original_seal",StarSoloIo.pinMap(pin(bundle.resolve("capture-files.json"),67108864,cancellation)),"full_original_inputs_required",true));
                }
                var result=StarSoloWorkflow.execute(absolute(options.get("--request")),root,cancellation);StarSoloBundle.finish(root,result,cancellation);
            }
            out.println("Completed scoped STARsolo "+mode+": "+root);err.println("WARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_STARsolo_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_STARsolo_RESULT";
            err.println(status+": "+failure+"\n"+ACTION+(owned?"\nWARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"):""));
            if(owned)try {
                for(String name:List.of("analysis-status.json","WARNINGS.md"))if(Files.exists(root.resolve(name),LinkOption.NOFOLLOW_LINKS))Files.copy(root.resolve(name),root.resolve("PRIOR-"+name));
                var diagnostic=Map.of("status",status,"results_admitted",false,"cause",failure.toString(),"required_action",ACTION);Files.writeString(root.resolve("analysis-status.json"),NextflowJson.json(diagnostic)+'\n',StandardCharsets.UTF_8);writeJson(root.resolve("FAILURE.json"),diagnostic);
                Files.writeString(root.resolve("WARNINGS.md"),"# "+status+"\n\nCAUSE: "+failure+"\n\nREQUIRED ACTION: "+ACTION+'\n',StandardCharsets.UTF_8);
                try(var trace=new PrintWriter(Files.newBufferedWriter(root.resolve("failure-stack.txt"),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW))){failure.printStackTrace(trace);}
            }catch(IOException diagnostic){err.println("Failure diagnostic write failed: "+diagnostic+". Retain the new owned output: "+root);}return code;
        }
    }
    private static Path absolute(String value)throws IOException {if(value==null||value.isBlank())throw new IOException("Explicit complete path required");return Path.of(value).toAbsolutePath().normalize();}
    private static Map<String,String> options(String[] args)throws IOException {
        if(args.length<2||args.length%2!=0)throw new IOException(HELP);var result=new LinkedHashMap<String,String>();for(int i=0;i<args.length;i+=2)if(!args[i].startsWith("--")||result.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Invalid/repeated STARsolo option\n"+HELP);
        Set<String> expected=switch(args[0]){case "--request"->Set.of("--request","--out");case "--verify"->Set.of("--verify","--scratch");case "--replay"->Set.of("--replay","--request","--out","--scratch");default->throw new IOException(HELP);};if(!result.keySet().equals(expected))throw new IOException("Select exactly one complete STARsolo command\n"+HELP);return result;
    }
}
