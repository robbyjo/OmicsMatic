/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed original BWA-MEM2 execution and whole private immutable native evidence verification. */
public final class BwaMem2ToolsCli {
    private BwaMem2ToolsCli() { }
    static final String HELP="""
        bwa-mem2-tools --request REQUEST.json --out NEW_DIRECTORY
        bwa-mem2-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        bwa-mem2-tools --replay PRIVATE_BUNDLE --request REQUEST.json --out NEW_DIRECTORY --scratch NEW_DIRECTORY

        Explicit INDEX or ALIGN, complete original BWA-MEM2 2.2.1/2.3 Linux x86_64 artifacts.
        Entire original reference/index/read bytes, source mate/name/ambiguity/clip behavior,
        bounded original execution and native complete reference/SAM/CIGAR/NM/MD audits.
        Native --verify uses the exact original producing JAR and does not execute Linux source.
        Official2.3 retains a2.2.1 banner and SAM version: artifact identity selects the release.
        See docs/bwa-mem2-tools.md for schemas, source scope, warnings and required actions.
        """;
    static final String ACTION="Inspect WARNINGS.md, FAILURE.json, original process stderr and native reports. Missing/forbidden exact prerequisites: SKIP3/exit3, skip dependent analysis and prepare the exact permitted complete runtime/index separately. Invalid input, source, integrity, numerical or capacity failure: FAIL2/exit2, no complete result. Retain every original input, source output, failed attempt and producing JAR; resolve the named cause before NEW output. Never subset reference/index/reads, rename original biological identifiers, replace unknown bases, repair metadata/banners or change expected results to pass. Original seed11 ambiguity filler is not biological sequence. Unmapped/unreported fields give no negative biological evidence; no optimal/unique mapping claim. Portable verification requires the original producing JAR; fresh replay requires entire unchanged original bytes/settings.";
    public static void main(String[] args){int result=run(args,System.out,System.err);if(result!=0)System.exit(result);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path root=null;boolean owned=false;Runnable cancellation=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("BWA-MEM2 interrupted; no incomplete result admitted");};
        try {
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            var options=options(args);String mode=args[0];Path saved=mode.equals("--request")?null:absolute(options.get(mode));root=absolute(options.get(mode.equals("--verify")?"--scratch":"--out"));directory(root.getParent());if(saved!=null)BwaMem2Files.disjoint(root,saved);Files.createDirectory(root);owned=true;writeJson(root.resolve("INVOCATION.json"),Map.of("argv",List.of(args),"whole_goal_complete",false));
            if(mode.equals("--verify")){
                BwaMem2Bundle.verify(saved,root.resolve("verification"),cancellation);writeJson(root.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_BWA_MEM2_VERIFICATION_ONLY","source_reexecuted",false));Files.writeString(root.resolve("WARNINGS.md"),"# NATIVE VERIFICATION ONLY\n\nSaved original bundle preserved; complete original reference/index/reads/SAM audits recomputed. Original Linux runtime/source was not rerun. "+ACTION+'\n',StandardOpenOption.CREATE_NEW);
            }else {
                if(mode.equals("--replay")){
                    BwaMem2Runtime.linux();Path scratch=absolute(options.get("--scratch"));BwaMem2Files.disjoint(scratch,root);BwaMem2Files.disjoint(scratch,saved);BwaMem2Bundle.verify(saved,scratch,cancellation);BwaMem2Bundle.admitReplay(saved,absolute(options.get("--request")));
                    writeJson(root.resolve("replay-origin.json"),Map.of("original_seal",pin(saved.resolve("capture-files.json"),67108864,cancellation),"whole_original_inputs_required",true,"baseline_native_verification",pin(scratch.resolve("COMPLETED.json"),1048576,cancellation)));
                }
                writeJson(root.resolve("producer.json"),BwaMem2Bundle.producer(cancellation));Path request=absolute(options.get("--request"));BwaMem2Workflow.execute(request,root,cancellation);var parsed=BwaMem2Request.read(root.resolve("request.json"));if(mode.equals("--replay"))BwaMem2Bundle.compareReplay(saved,root,parsed,cancellation);BwaMem2Bundle.finish(root,parsed,cancellation);
            }
            out.println("Completed scoped BWA-MEM2 "+mode+": "+root);err.println("WARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_BWA_MEM2_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_BWA_MEM2_RESULT";err.println(status+": "+failure+'\n'+ACTION+(owned?"\nWARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md"):""));
            if(owned)try{
                for(String name:List.of("analysis-status.json","WARNINGS.md","COMPLETED.json"))if(Files.exists(root.resolve(name),LinkOption.NOFOLLOW_LINKS))Files.move(root.resolve(name),root.resolve("PRIOR-"+name));
                var diagnostic=Map.of("status",status,"results_admitted",false,"cause",failure.toString(),"required_action",ACTION);writeJson(root.resolve("analysis-status.json"),diagnostic);writeJson(root.resolve("FAILURE.json"),diagnostic);Files.writeString(root.resolve("WARNINGS.md"),"# "+status+"\n\nCAUSE: "+failure+"\n\nREQUIRED ACTION: "+ACTION+'\n',StandardOpenOption.CREATE_NEW);try(var trace=new PrintWriter(Files.newBufferedWriter(root.resolve("failure-stack.txt"),StandardOpenOption.CREATE_NEW))){failure.printStackTrace(trace);}
            }catch(IOException diagnostic){err.println("Failure diagnostics incomplete; retain owned output "+root+": "+diagnostic);}return code;
        }
    }
    private static Path absolute(String value)throws IOException{if(value==null||value.isBlank())throw new IOException("Explicit BWA-MEM2 input/output path required");return Path.of(value).toAbsolutePath().normalize();}
    private static Map<String,String> options(String[] args)throws IOException{
        if(args.length<2||args.length%2!=0)throw new IOException(HELP);var result=new LinkedHashMap<String,String>();for(int i=0;i<args.length;i+=2)if(!args[i].startsWith("--")||result.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Repeated/invalid BWA-MEM2 option\n"+HELP);
        Set<String> expected=switch(args[0]){case"--request"->Set.of("--request","--out");case"--verify"->Set.of("--verify","--scratch");case"--replay"->Set.of("--replay","--request","--out","--scratch");default->throw new IOException(HELP);};if(!result.keySet().equals(expected))throw new IOException("Select exactly one complete BWA-MEM2 command\n"+HELP);return result;
    }
}
