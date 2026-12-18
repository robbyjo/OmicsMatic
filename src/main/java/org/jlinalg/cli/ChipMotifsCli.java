/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** P013 peak and P235 intronic VNTR analyses. */
public final class ChipMotifsCli {
    private ChipMotifsCli() {}
    private static final String HELP = """
            chip-motifs peaks --peaks peaks.narrowPeak --sizes chrom.sizes --blacklist mask.bed --out NEW
            chip-motifs chip --runtime DIR --primary peaks.fa --control upstream.fa
              --database jaspar.meme --background genome.bfile --out NEW
            chip-motifs dreme --runtime DIR --primary peaks.fa --control upstream.fa --out NEW
              Use paired 200 bp DNA windows for chip. Supply the centered 100 bp segments for dreme.
              Both require private MEME Suite 4.12.0.
            chip-motifs streme --runtime DIR --primary H3.fa --control other.fa --minw N --maxw N --out NEW
              Requires private STREME 5.5.4 and explicit DNA widths from 3 through 30.
            chip-motifs vntr --words printed.tsv --sequences tracts.fa --groups groups.tsv --out NEW
              All external tools accept --timeout SECONDS per process (default 86400).
              See docs/literature/chip-motifs.md. Read WARNINGS.md and analysis-status.json.
              SKIP3 means restore missing prerequisites when permitted. FAIL2 means check options,
              inputs and logs. Retry with a new output directory. NO_RESULT preserves empty findings.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    private static boolean analyze(String action,ChipMotifRun r) throws IOException,InterruptedException {
        return switch (action) {
            case "peaks" -> {
                long n=ChipPeakPairs.select(r.file("peaks"),r.file("sizes"),r.file("blacklist"),r.output);
                r.manifest.put("retained_pairs",n);
                r.warnings.add("Extract both BED4 sets from the same assembly in order. Check exclusions in pairs.tsv.");
                yield n>0;
            }
            case "vntr" -> {
                long n=MucinVntr.analyze(r.file("words"),r.file("sequences"),r.file("groups"),r.output);
                r.manifest.put("word_hits",n);
                r.warnings.add("P235 Note S1 describes 24-mers but prints five 30-base words. All 30 bases used. "
                        +"Exclusivity refers only to the supplied groups and tracts.");
                yield n>0;
            }
            case "chip","dreme","streme" -> r.execute(action);
            default -> throw new IOException("Unknown action");
        };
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
            var allowed = switch (action) {
                case "peaks" -> Set.of("peaks","sizes","blacklist","out");
                case "vntr" -> Set.of("words","sequences","groups","out");
                case "dreme" -> Set.of("primary","control","runtime","timeout","out");
                case "chip" -> Set.of("primary","control","runtime","background","database","timeout","out");
                case "streme" -> Set.of("primary","control","runtime","minw","maxw","timeout","out");
                default -> throw new IllegalArgumentException("Use peaks, chip, dreme, streme or vntr");
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            boolean external=Set.of("chip","dreme","streme").contains(action);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("external_execution",external);
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var task=new ChipMotifRun(options,root,work,output,manifest,warnings);
                    boolean result=analyze(action,task);
                    task.verify();
                    status=result ? "completed" : "NO_RESULT";
                    if (!result) warnings.add(0,"NO_RESULT. No eligible pairs, word hits or reported motifs. Check input selection and thresholds before interpreting.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException || ex instanceof NoSuchFileException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore readable inputs. " + (external ?
                            "Check Linux, the private suite and its dependencies. Use docs/literature/chip-motifs/prepare.py if permitted. Otherwise skip this analysis. " : "") :
                            "FAIL2. Check the inputs, options and any step logs. ") + message(ex) +
                            ". See chip-motifs --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# chip-motifs "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (external) FollowupSupport.externalTransaction(options,"chip-motifs "+action,job);
            else FollowupSupport.transaction(options,"chip-motifs "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See chip-motifs --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
