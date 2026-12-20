/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Convert supplied SPLiT-Pipe count tables or apply P085 post-correction filters. */
public final class SplitPipeCli {
    private SplitPipeCli() {}
    private static final String HELP="""
            splitpipe trailmaker --libraries libraries.tsv --stage filtered|unfiltered [--cutoffs thresholds.tsv]
              [--p158 true] --out NEW
            splitpipe ranks --cells cell_metadata.csv --stage filtered|unfiltered [--cutoffs thresholds.tsv] --out NEW
              Combine Parse expression exports or report barcode ranks, sample medians and well totals.
              Original Trailmaker and automatic cell calling skipped. See docs/literature/trailmaker.md.
            splitpipe dge --matrix COUNTS.mtx --genes GENES.csv --cells CELL_METADATA.csv [--sample NAME] --out NEW
            splitpipe qc --input POST_CORRECTION.tsv --out NEW
              Plain or gzip inputs. DGE requires cells by genes. Sample limits matrix and barcodes only.
              QC columns: cell_barcode, Batch, total_counts, pct_counts_mt, doublet_scores (tab separated).
            WARNING. Raw processing and CellBender skipped. Supply suitable inputs. Review barcode collisions.
            SKIP3. Restore missing files or skip. FAIL2. Correct inputs or options and use a fresh directory.
            NO_RESULT. No cells retained. Inspect WARNINGS.md. See docs/literature/splitpipe.md.
            """;

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length<=2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            String mode=args[0];
            if (mode.equals("trailmaker") || mode.equals("ranks")) {
                var opts=options(Arrays.copyOfRange(args,1,args.length),mode.equals("ranks")
                        ? Set.of("cells","stage","cutoffs","out")
                        : Set.of("libraries","stage","cutoffs","p158","out"));
                return TrailmakerRanks.run(mode,opts,out,err);
            }
            boolean dge=mode.equals("dge");
            if (!dge && !mode.equals("qc")) throw new IllegalArgumentException("Choose dge, qc, trailmaker or ranks");
            var options=options(Arrays.copyOfRange(args,1,args.length),
                    dge?Set.of("matrix","genes","cells","sample","out"):Set.of("input","out"));
            var inputs=dge?List.of("matrix","genes","cells"):List.of("input");
            for (String name:inputs) required(options,name);
            if (options.containsKey("sample")) required(options,"sample");
            transaction(Map.of("out",required(options,"out")),"splitpipe "+mode,(root,manifest)->{
                manifest.put("options",options);
                warnings.add("WARNING. Raw processing, cell calling, CellBender and Scrublet execution skipped. "
                        +"Supply the appropriate count tables or corrected QC metrics. P085 software version unspecified.");
                var stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    Map<String,Path> files=new TreeMap<>();
                    Map<String,String> hashes=new TreeMap<>();
                    for (String name:inputs) {
                        if (!options.containsKey(name)) continue;
                        Path path=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable --"+name);
                        hashes.put(name,FollowupSupport.hash(path));
                        files.put(name,path);
                    }
                    manifest.put("input_sha256",hashes);
                    var metrics=dge?SplitPipeDge.run(files,stage,options.get("sample"),warnings)
                            :SplitPipeQc.run(files.get("input"),stage,warnings);
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,"NO_RESULT. No retained cells. Check counts, sample labels and filters.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check matrix, labels and options. ")+
                            message(ex)+". See splitpipe --help and retry in a fresh directory.");
                }
                if (exit[0]==0) {
                    try (var files=Files.list(stage)) {
                        for (Path p:files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(stage);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# splitpipe "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See splitpipe --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
