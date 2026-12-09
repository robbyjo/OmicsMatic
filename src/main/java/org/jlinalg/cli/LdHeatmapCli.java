/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Genotype-data-frame and precomputed-matrix operations from LDheatmap 1.0-5. */
final class LdHeatmapCli {
    private LdHeatmapCli() {}
    static final String HELP = """
            ldheatmap plot --matrix FILE [--measure r2|dprime] [--positions FILE] [--flip true] [--colors FILE] --out NEW
            ldheatmap genotypes --genotypes FILE [--measure r2|dprime] [--positions FILE] [--flip true] [--colors FILE] --out NEW
            ldheatmap original --help
            plot takes a labeled square CSV/TSV matrix and displays its supplied upper triangle.
            genotypes takes sample rows and biallelic marker columns with diploid hard calls 0, 1 or 2.
            Positions: marker,position in input order (physical bases); otherwise an assumed 1 kb grid.
            Products: ld.tsv, pairs.tsv, markers.tsv, heatmap.svg, manifest and warnings.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args,1,args.length);
        if (operation.equals("original")) return LdHeatmapOriginal.run(tail,out,err);
        if (!Set.of("plot","genotypes").contains(operation)) {
            err.println("FAIL2. Unknown operation. See ldheatmap --help.");
            return 2;
        }
        if (tail.length == 1 && Set.of("--help","-h","help").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        String input = operation.equals("plot") ? "matrix" : "genotypes";
        try {
            var opts = FollowupSupport.options(tail,Set.of(input,"out","measure","positions","flip","colors"));
            return VariantScoreAnalysis.execute("LDheatmap",operation,opts,out,err,(dir,manifest,warnings) -> {
                String measure = opts.getOrDefault("measure","r2");
                if (!Set.of("r2","dprime").contains(measure)) throw new IOException("Choose --measure r2 or dprime");
                var paths = new LinkedHashMap<String,Path>();
                paths.put(input,Path.of(FollowupSupport.required(opts,input)));
                for (String opt : List.of("positions","colors")) if (opts.containsKey(opt)) paths.put(opt,Path.of(opts.get(opt)));
                for (var entry : paths.entrySet()) {
                    if (!Files.isRegularFile(entry.getValue())) throw new VariantScoreAnalysis.Unavailable("Missing --" + entry.getKey() + " " + entry.getValue());
                    manifest.put(entry.getKey() + "_sha256",FollowupSupport.hash(entry.getValue()));
                }
                var data = LdHeatmapData.read(paths.get(input),paths.get("positions"),operation.equals("genotypes"),measure,warnings);
                String[] palette=LdHeatmapSvg.palette(paths.get("colors"));
                boolean flip=FollowupSupport.bool(opts,"flip",false);
                data.write(dir,palette);
                LdHeatmapSvg.write(dir.resolve("heatmap.svg"),data,measure,flip,palette);
                manifest.put("colors_high_to_low",List.of(palette));
                manifest.put("flip",flip);
                manifest.put("measure",measure);
                manifest.put("input_markers",data.inputMarkers);
                manifest.put("plotted_markers",data.markers.size());
                manifest.put("samples",data.samples);
                manifest.put("position_source",data.assumedMap ? "assumed_1kb" : "supplied_bp");
                manifest.put("algorithm",operation.equals("plot") ? "supplied upper triangle" : "genetics::LD.genotype unphased diploid maximum likelihood");
                manifest.put("ldheatmap_revision","510c60056c371127c4a2fc63c0d1b032717bde62");
                for (var entry : paths.entrySet()) if (!manifest.get(entry.getKey()+"_sha256").equals(FollowupSupport.hash(entry.getValue())))
                    throw new IOException("Input changed while processing --" + entry.getKey());
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldheatmap --help.");
            return 2;
        }
    }
}
