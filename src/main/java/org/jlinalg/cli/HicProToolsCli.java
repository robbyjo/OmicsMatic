/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed complete original standalone HiC-Pro and immutable portable native evidence. */
public final class HicProToolsCli {
    private HicProToolsCli(){ }
    static final String HELP="""
        hicpro-tools --request REQUEST.json --out NEW_DIRECTORY
        hicpro-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        hicpro-tools --export-setup NEW_DIRECTORY
        hicpro-tools --chromosome-counts CONTACTS.pairs[.gz] [--bin-size BP]
        Counts cis contacts and both trans endpoints from the seven mapped pairix columns.

        Complete standalone original HiC-Pro3.1.0 FASTQ-to-ICE workflow.
        Exact Linux source/dependency runtime; Windows supports saved native verification.
        Every original sample, library, contig, class, duplicate key and raw pixel is audited.
        Original DNase ignores process_bam=true; use class TSVs and native reports.
        Separate full original ICE API replays must match all matrix/bias bytes and converge.
        Any nonconverged requested normalization gives FAIL2/exit2 and no complete result.
        Missing/forbidden prerequisites give SKIP3/exit3; dependent analysis is skipped.
        Preserve the original inputs, failed attempts, complete source outputs and producing JAR.
        Whole-paper reproduction, optimal mapping and a native ICE refit are not certified.
        See docs/hicpro-tools.md and the exported SETUP.md and request-example.json.
        """;
    public static void main(String[] args){int result=run(args,System.out,System.err);if(result!=0)System.exit(result);}
    public static int run(String[] args,PrintStream out,PrintStream err){
        Path owned=null;boolean created=false;Runnable cancellation=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("HiC-Pro interrupted; no complete result");};
        try{
            if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
            if (args.length > 0 && args[0].equals("--chromosome-counts")) {
                boolean binned = args.length == 4 && args[2].equals("--bin-size");
                if (args.length != 2 && !binned) {
                    err.println("ERROR: Use --chromosome-counts CONTACTS.pairs[.gz] [--bin-size BP]");
                    return 2;
                }
                try (var reader = NfcoreHic210Audit.decoded(Path.of(args[1]))) {
                    var counts = binned
                            ? org.jlinalg.omics.contact.ChromosomeContactCounts.count(reader, Long.parseLong(args[3]))
                            : org.jlinalg.omics.contact.ChromosomeContactCounts.count(reader);
                    out.println("chrom\tcis_count\ttrans_count\ttrans_first\ttrans_second"
                            + (binned ? "\tcis_diagonal_contacts\tcis_matrix_row_sum" : ""));
                    for (var entry : counts.entrySet()) {
                        var n = entry.getValue();
                        out.println(entry.getKey() + "\t" + n.cis() + "\t" + n.trans()
                                + "\t" + n.transFirst() + "\t" + n.transSecond()
                                + (binned ? "\t" + n.cisDiagonalContacts() + "\t" + n.cisMatrixRowSum() : ""));
                    }
                    if (out.checkError()) throw new IOException("Unable to write chromosome counts");
                    return 0;
                } catch (IOException | IllegalArgumentException | ArithmeticException failure) {
                    err.println("ERROR: " + failure.getMessage());
                    err.println("Check the input path, gzip integrity, seven mapped pairix columns and positive bin size. "
                            + "Discard any incomplete output and rerun.");
                    return 2;
                }
            }
            if(args.length==2&&args[0].equals("--export-setup")){owned=absolute(args[1]);directory(owned.getParent());Files.createDirectory(owned);created=true;HicProSetup.exportInto(owned,cancellation);Files.writeString(owned.resolve("WARNINGS.md"),"# SETUP EXPORT ONLY\n\nNo runtime or analysis was executed. Read SETUP.md. "+HicProWorkflow.ACTION+'\n',StandardOpenOption.CREATE_NEW);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_HICPRO_SETUP_EXPORT_ONLY","analysis_executed",false));out.println("Exported exact HiC-Pro setup assets: "+owned);return 0;}
            var options=options(args);boolean verify=args[0].equals("--verify");Path input=absolute(options.get(verify?"--verify":"--request"));owned=absolute(options.get(verify?"--scratch":"--out"));directory(owned.getParent());HicProIo.disjoint(owned,input);Files.createDirectory(owned);created=true;writeJson(owned.resolve("INVOCATION.json"),Map.of("argv",List.of(args),"whole_goal_complete",false));
            if(verify){HicProBundle.verify(input,owned.resolve("verification"),cancellation);Files.writeString(owned.resolve("WARNINGS.md"),"# NATIVE VERIFICATION ONLY\n\nThe original Linux source was not reexecuted.\n\n"+HicProWorkflow.WARNING,StandardOpenOption.CREATE_NEW);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","PASS_PORTABLE_NATIVE_HICPRO_VERIFICATION_ONLY","source_reexecuted",false,"whole_goal_complete",false));}
            else{Pin producingJar=HicProBundle.producer(cancellation);HicProWorkflow.execute(input,owned,cancellation);HicProBundle.finish(owned,producingJar,cancellation);writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_HICPRO310","private_bundle",owned.resolve("bundle").toString(),"producer",producingJar,"whole_goal_complete",false));}
            out.println("Completed scoped HiC-Pro "+(verify?"native verification":"original source workflow")+": "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(IOException|RuntimeException|LinkageError|OutOfMemoryError failure){
            int code=failure instanceof NextflowProcess.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_HICPRO_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_HICPRO_RESULT";err.println(status+": "+failure+"\nREQUIRED ACTION: "+HicProWorkflow.ACTION+(created?"\nWARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"):""));
            if(created)try{
                for(Path directory:List.of(owned,owned.resolve("bundle")))for(String name:List.of("WARNINGS.md","COMPLETED.json","analysis-status.json",HicProBundle.SEAL)){Path file=directory.resolve(name);if(Files.exists(file,LinkOption.NOFOLLOW_LINKS))Files.move(file,directory.resolve("PRIOR-"+name));}
                var diagnostic=Map.of("status",status,"results_admitted",false,"cause",failure.toString(),"required_action",HicProWorkflow.ACTION);writeJson(owned.resolve("FAILURE.json"),diagnostic);writeJson(owned.resolve("analysis-status.json"),diagnostic);Files.writeString(owned.resolve("WARNINGS.md"),"# "+status+"\n\nCAUSE: "+failure+"\n\nREQUIRED ACTION: "+HicProWorkflow.ACTION+'\n',StandardOpenOption.CREATE_NEW);try(var trace=new PrintWriter(Files.newBufferedWriter(owned.resolve("failure-stack.txt"),StandardOpenOption.CREATE_NEW))){failure.printStackTrace(trace);}
            }catch(IOException diagnostic){err.println("Failure diagnostics incomplete; preserve owned output "+owned+": "+diagnostic);}return code;
        }
    }
    private static Path absolute(String text)throws IOException{if(text==null||text.isBlank())throw new IOException("Explicit original HiC-Pro input/output path required");return Path.of(text).toAbsolutePath().normalize();}
    private static Map<String,String> options(String[] args)throws IOException{
        if(args.length<2||args.length%2!=0)throw new IOException(HELP);var values=new LinkedHashMap<String,String>();for(int i=0;i<args.length;i+=2)if(values.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Repeated HiC-Pro option\n"+HELP);var expected=switch(args[0]){case"--request"->Set.of("--request","--out");case"--verify"->Set.of("--verify","--scratch");default->throw new IOException(HELP);};if(!values.keySet().equals(expected))throw new IOException("Select exactly one full HiC-Pro command\n"+HELP);return values;
    }
}
