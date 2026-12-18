/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** CellOracle 0.12.0 scoring and R021 notebook summaries. */
public final class CellOracleCli {
    private CellOracleCli() {}

    private static final String HELP = """
            celloracle score --cells CELL_SHIFTS.tsv[.gz] [--details true] --out NEW
              Header: condition cell cluster x y pseudotime dx dy rx ry (tab-separated).
              One contiguous block per _KO or _OE condition, same cell order and trajectory.
              Input shifts and randomized shifts must be supplied. Grid size 40, k=50,
              smooth=0.8, min mass=0.005. Optional grid.tsv can be very large.
            celloracle summarize --scores SCORES.tsv --out NEW
              First column condition, then cluster scores. Keep _KO and _OE suffixes.
              R021 summary statistics, top five per cluster, selected column z scores.
            Check WARNINGS.md and analysis-status.json. NO_RESULT means no usable scores.
            SKIP3 means restore missing inputs if allowed or skip. FAIL2 means inspect
            the named file or field, correct the problem and use a fresh directory.
            See docs/literature/celloracle.md. No upstream regulatory model fitting.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean score=action.equals("score");
            if (!score && !action.equals("summarize")) throw new IllegalArgumentException("Choose score or summarize");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    score?Set.of("cells","details","out"):Set.of("scores","out"));
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("reference","CellOracle 0.12.0 / R021 notebooks F, G and H");
                manifest.put("study_revision","91630a160f2fb62bf7a1cec3df4643fb7e5ede46");
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    String name=score?"cells":"scores";
                    Path file=Path.of(FollowupSupport.required(options,name));
                    if (!Files.isRegularFile(file) || !Files.isReadable(file))
                        throw new NoSuchFileException("Supply a readable --"+name+" file");
                    String hash=FollowupSupport.hash(file);
                    manifest.put("input_sha256",hash);
                    Map<String,Long> totals;
                    if (score) {
                        warnings.add("R021 G uses the CellOracle inner product. Verify that coordinates, pseudotime, shifts and randomized shifts share one embedding. No network inference or cell perturbation simulation was run.");
                        totals=CellOracleScore.score(file,output,FollowupSupport.bool(options,"details",false),warnings);
                    } else {
                        warnings.add("Notebook H ranks available scores separately by mode. Check ties, missing cells and selection.tsv.");
                        totals=CellOracleSummary.summarize(file,output,warnings);
                    }
                    if (!hash.equals(FollowupSupport.hash(file))) throw new IOException("Input changed while running");
                    manifest.put("totals",new TreeMap<>(totals));
                    status=totals.get(score?"scored":"observed")==0?"NO_RESULT":"completed";
                    if (status.equals("NO_RESULT")) warnings.add(0,"NO_RESULT. No available scores. Check cluster sizes, pseudotime range and missing observations.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore readable inputs or skip. ":"FAIL2. Check labels, options and values. ")+message(ex)+". See celloracle --help and retry in a new directory.");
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
                Files.writeString(root.resolve("WARNINGS.md"),"# celloracle "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            FollowupSupport.transaction(options,"celloracle "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See celloracle --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
