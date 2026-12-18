/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Comparative mouse assembly placement and EU-seq alignment. */
public final class MouseMappingCli {
    private MouseMappingCli() {}
    private static final String HELP = """
            mouse-mapping mashmap --runtime DIR --queries unplaced.fa --targets chromosomes.fa --out NEW
            mouse-mapping summarize --paf map.paf --queries unplaced.fa --targets chromosomes.fa --out NEW
              P164 uses MashMap 3.1.1 --pi 95 -f one-to-one. Compare scores.tsv and queries.tsv.
              Ties and unmapped queries are retained. Evaluate Hi-C evidence separately.
            mouse-mapping index --runtime DIR --reference mm10.fa --out NEW
            mouse-mapping align --runtime DIR --index INDEX_DIR --reads trimmed.fq.gz [--reads2 mate.fq.gz]
              [--mask rRNA-tRNA.bed] --out NEW
            mouse-mapping filter --sam alignments.sam [--mask rRNA-tRNA.bed] --out NEW
              P113 uses BWA-MEME 1.0.4 learned alignment with -7 -Y. Use a trusted index from this command.
              Check memory and storage before building a learned index. Filtering keeps MAPQ >= 10
              and excludes overlaps only when --mask is supplied. Use pretrimmed reads for study work.
              Linux runtime commands accept --threads N (default 2) and --timeout SECONDS (default 86400).
              Read WARNINGS.md and analysis-status.json. SKIP3 means restore missing prerequisites
              when permitted. FAIL2 means check inputs, runtimes and logs. NO_RESULT preserves empty calls.
              See docs/literature/mouse-mapping.md. Use new output directories.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    private static boolean analyze(String action,MouseMappingRun r) throws IOException,InterruptedException {
        return switch (action) {
            case "mashmap","summarize" -> r.map(action.equals("mashmap"));
            case "index" -> r.index();
            case "align" -> r.align();
            case "filter" -> r.filter(r.file("sam"));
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
                case "mashmap" -> Set.of("queries","targets","runtime","threads","timeout","out");
                case "summarize" -> Set.of("queries","targets","paf","out");
                case "index" -> Set.of("reference","runtime","threads","timeout","out");
                case "align" -> Set.of("index","reads","reads2","mask","runtime","threads","timeout","out");
                case "filter" -> Set.of("sam","mask","out");
                default -> throw new IllegalArgumentException("Use mashmap, summarize, index, align or filter");
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            boolean external=Set.of("mashmap","index","align").contains(action);
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("external_execution",external);
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var task=new MouseMappingRun(options,root,work,output,manifest,warnings);
                    boolean result=analyze(action,task);
                    task.verify();
                    status=result ? "completed" : "NO_RESULT";
                    if (!result) warnings.add(0,"NO_RESULT. No mapped queries or retained alignments. Check inputs and thresholds.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException || ex instanceof NoSuchFileException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore readable inputs. " + (external ?
                            "Check Linux, the private tool installation and its dependencies. Use docs/literature/mouse-mapping/prepare.py if permitted. Otherwise skip this analysis. " : "") :
                            "FAIL2. Check the inputs, options and any step logs. ") + message(ex) +
                            ". See mouse-mapping --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# mouse-mapping "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            if (external) FollowupSupport.externalTransaction(options,"mouse-mapping "+action,job);
            else FollowupSupport.transaction(options,"mouse-mapping "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See mouse-mapping --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
