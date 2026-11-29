/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed original Juicer CPU1.6 maps and complete portable native verification. */
public final class JuicerToolsCli {
    private JuicerToolsCli(){ }
    static final String HELP="""
        juicer-tools --request REQUEST.json --out NEW_DIRECTORY
        juicer-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        juicer-tools --export-setup NEW_DIRECTORY

        Explicit FASTQ_TO_RAW_BP_MAPS or FASTQ_TO_NORMALIZED_BP_MAPS request.
        Both execute the complete unchanged CPU Juicer1.6 workflow.
        Original BWA0.7.17-r1188, Tools1.19.02, JDK8 and exact permitted Linux runtime.
        Every supplied reference/packed-index base, read/SAM alignment, fragment,
        duplicate representative and raw map cell is checked in Java.
        Normalized mode requires KR/VC/VC_SQRT/SCALE on all active local grids.
        Missing/all-NaN requested normalization: FAIL2/exit2, no complete result.
        Explicit raw mode admits raw maps; unavailable fits stay unreportable.
        Missing/forbidden prerequisites: SKIP3/exit3, dependent analysis skipped.
        Default GPU HiCCUPS is skipped in this CPU profile; inspect WARNINGS.md.
        Explicit CPU/paper-specific downstream callers require separate qualification.
        Use the identical retained producing JAR for Windows/Linux native verification.
        No biological mapping optimality, native refit or whole-paper QC is certified.
        See docs/juicer-tools.md and exported SETUP.md and request-example.json.
        """;
    public static void main(String[] args){int code=run(args,System.out,System.err);if(code!=0)System.exit(code);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Juicer interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if(args.length==2&&args[0].equals("--export-setup")){
                owned=absolute(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;var files=new LinkedHashMap<String,Pin>();
                for(String name:List.of("LOCK.json","bind_runtime.py","SETUP.md","request-example.json","LICENSE-Juicer.txt","LICENSE-Juicebox.txt","LICENSE-BWA-bntseq.txt","LICENSE-BWA-GPL.txt")){Path p=owned.resolve(name);Files.write(p,JuicerRuntime.resource(name),StandardOpenOption.CREATE_NEW);files.put(name,pin(p,2097152,check));}
                JuicerRuntime.lock();writeJson(owned.resolve("SETUP-MANIFEST.json"),Map.of("kind","JUICER_SETUP_ASSETS_ONLY","files",files,"runtime_profile",JuicerRuntime.LOCK_PIN,"installation_or_analysis_performed",false));Files.writeString(owned.resolve("WARNINGS.md"),"# SETUP EXPORT ONLY\n\nNo runtime or analysis executed. Follow SETUP.md.\n\n"+JuicerWorkflow.ACTION+'\n',StandardOpenOption.CREATE_NEW);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_JUICER_SETUP_EXPORT_ONLY","analysis_executed",false));out.println("Exported Juicer setup: "+owned);return 0;
            }
            var options=options(args);boolean verify=args[0].equals("--verify");Path input=absolute(options.get(verify?"--verify":"--request"));owned=absolute(options.get(verify?"--scratch":"--out"));directory(owned.getParent());HicProIo.disjoint(owned,input);Files.createDirectory(owned);created=true;writeJson(owned.resolve("INVOCATION.json"),Map.of("argv",List.of(args),"whole_goal_complete",false));
            if(verify){JuicerBundle.verify(input,owned.resolve("verification"),check);Files.writeString(owned.resolve("WARNINGS.md"),"# NATIVE VERIFICATION ONLY\n\nOriginal Linux source was not reexecuted.\n\n"+JuicerWorkflow.WARNING,StandardOpenOption.CREATE_NEW);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_JUICER_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}
            else{Pin producing=JuicerBundle.producer(check);var result=JuicerWorkflow.execute(input,owned,check);JuicerBundle.finish(owned,producing,check);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_JUICER16_CPU_BP_MAPS","operation",result.mode().name(),"source_normalizations_available",result.normalizationsAvailable(),"private_bundle",owned.resolve("bundle").toString(),"producer",producing,"whole_goal_complete",false));if(!result.normalizationsAvailable())err.println("WARNING: RAW MAPS ONLY. Source normalizations are FAIL2/unreportable; dependent normalized analyses must be skipped. Read "+owned.resolve("WARNINGS.md"));}
            out.println("Completed scoped Juicer "+(verify?"native verification":"CPU map workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_JUICER_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_JUICER_RESULT";err.println(status+": "+failure+"\nREQUIRED ACTION: "+JuicerWorkflow.ACTION+(created?"\nWARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"):""));
            if(created)try{
                for(Path root:List.of(owned,owned.resolve("bundle")))for(String name:List.of("WARNINGS.md","COMPLETED.json","WORKFLOW-COMPLETED.json",JuicerBundle.SEAL)){Path p=root.resolve(name);if(Files.exists(p,LinkOption.NOFOLLOW_LINKS))Files.move(p,root.resolve("PRIOR-"+name));}
                var diagnostic=Map.of("status",status,"results_admitted",false,"cause",failure.toString(),"required_action",JuicerWorkflow.ACTION);writeJson(owned.resolve("FAILURE.json"),diagnostic);writeJson(owned.resolve("analysis-status.json"),diagnostic);Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\nCAUSE: "+failure+"\n\nREQUIRED ACTION: "+JuicerWorkflow.ACTION+'\n',StandardOpenOption.CREATE_NEW);try(var stack=new PrintWriter(Files.newBufferedWriter(owned.resolve("failure-stack.txt"),StandardOpenOption.CREATE_NEW))){failure.printStackTrace(stack);}
            }catch(IOException secondary){err.println("Failure diagnostics incomplete; keep the entire owned directory "+owned+": "+secondary);}return code;
        }
    }
    private static Path absolute(String s)throws IOException {if(s==null||s.isBlank())throw new IOException("Explicit original Juicer path required");return Path.of(s).toAbsolutePath().normalize();}
    private static Map<String,String> options(String[] args)throws IOException {
        if(args.length!=4)throw new IOException(HELP);var values=new LinkedHashMap<String,String>();for(int i=0;i<args.length;i+=2)if(values.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Repeated Juicer option\n"+HELP);Set<String> expected=switch(args[0]){case"--request"->Set.of("--request","--out");case"--verify"->Set.of("--verify","--scratch");default->throw new IOException(HELP);};if(!values.keySet().equals(expected))throw new IOException(HELP);return values;
    }
}
