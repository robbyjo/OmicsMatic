/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** P036 human somatic sequencing. Commands never submit work to a scheduler. */
public final class DuplexPipeCli {
    private DuplexPipeCli() {}

    private static final String HELP = """
            duplexpipe run --read1 R1.fq.gz --read2 R2.fq.gz --sample ID --library ID --reference REF.fa
              --bed TARGETS.bed --fgbio fgbio-2.2.1.jar --vardict DIR --out NEW
              [--structure 8M1S142T] [--threads 2] [--timeout 86400]
            duplexpipe resume --bam CLIPPED.bam --sample ID --reference REF.fa --bed TARGETS.bed
              --vardict DIR --out NEW [--threads 2] [--timeout 86400]
            Linux run and resume need SAMtools 1.19.2, Sambamba 1.0, mosdepth 0.3.5, VarDictJava 1.8.3,
            Java, Rscript and Perl. Put programs on PATH or specify --samtools, --sambamba, --mosdepth,
            --rscript, --perl. For run also provide BWA 0.7.17 on PATH or --bwa. Supply an indexed FASTA.
            duplexpipe pairs --bam CLIPPED.bam --out NEW
              Native P036 pair filter. Coordinate-sort the emitted pair-order BAM before indexing.
            duplexpipe counts --pileup SINGLE_SAMPLE.mpileup[.gz] --out NEW
              Native literal tally. ALT is original depth. Indel letters also count toward DEPTH.
            Read WARNINGS.md and analysis-status.json. SKIP3 means restore prerequisites when permitted
            or skip. FAIL2 means check the named step and inputs. NO_RESULT records a valid empty outcome.
            See docs/literature/duplexpipe.md. No VEP annotation or historical patient analysis.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    static Set<String> allowed(String mode) {
        if (mode.equals("pairs")) return Set.of("bam","out");
        if (mode.equals("counts")) return Set.of("pileup","out");
        Set<String> common = new HashSet<>(List.of("sample","reference","bed","vardict","threads","timeout",
                "samtools","sambamba","mosdepth","rscript","perl","out"));
        switch (mode) {
            case "run" -> common.addAll(List.of("read1","read2","library","structure","fgbio","bwa"));
            case "resume" -> common.add("bam");
            default -> throw new IllegalArgumentException("Choose run, resume, pairs or counts");
        }
        return common;
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            var allowed = allowed(action);
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            boolean external=Set.of("run","resume").contains(action);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("external_execution",external);
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var task=new DuplexPipeRun(options,root,work,output,manifest,warnings);
                    boolean result=task.run(action);
                    task.verify();
                    status=result ? "completed" : "NO_RESULT";
                    if (!result) warnings.add(0,"NO_RESULT. No qualifying observations or no variant calls. Review the stage counts before interpreting.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VarDictFiles.Missing || ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException || ex instanceof NoSuchFileException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore readable inputs. " + (external ?
                            "Check Linux, the private tool installation and its dependencies. See docs/literature/duplexpipe.md for setup if permitted. Otherwise skip this analysis. " : "") :
                            "FAIL2. Check the inputs, options and any step logs. ") + message(ex) +
                            ". See duplexpipe --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(output)) {
                        for (Path p : files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# duplexpipe "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (external) FollowupSupport.externalTransaction(options,"duplexpipe "+action,job);
            else FollowupSupport.transaction(options,"duplexpipe "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See duplexpipe --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
