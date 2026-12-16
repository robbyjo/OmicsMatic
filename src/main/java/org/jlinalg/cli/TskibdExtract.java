/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;

final class TskibdExtract {
    static final String HELP="""
            tskibd extract --trees FILE.trees (--bp-per-cm N | --map FILE) --sample-window BP --min-cm CM --out NEW [--chromosome N]
            Extract MRCA segments from a complete binary tskit genealogy. The genotype
            samples must be contiguous leaf node IDs starting at zero, with one root per marginal tree.
            A variable map has two headerless columns (bp, cM). Beyond its last coordinate the
            rate is the last cumulative cM divided by last bp, as in the original.
            segments.ibd uses the seven original columns, higher haplotype ID first, zero-based
            physical boundaries, and a strict > minimum genetic length. Sampling follows the v0.0.2
            source. Trees ending on a window multiple may be skipped. A site forces a tree visit.
            """;

    private TskibdExtract() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("trees","bp-per-cm","map","sample-window","min-cm","chromosome","out"));
            return VariantScoreAnalysis.execute("tskibd","extract",opts,out,err,(work,manifest,warnings)->{
                Path file=Path.of(FollowupSupport.required(opts,"trees"));
                if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply an uncompressed binary .trees file");
                if (opts.containsKey("map")==opts.containsKey("bp-per-cm")) throw new IOException("Supply exactly one of --bp-per-cm or --map");
                TskibdRate rate;
                if (opts.containsKey("map")) {
                    Path map=Path.of(opts.get("map"));
                    if (!Files.isRegularFile(map)) throw new VariantScoreAnalysis.Unavailable("Restore the headerless physical/genetic map");
                    rate=TskibdRate.read(map);
                    manifest.put("map_sha256",FollowupSupport.hash(map));
                } else {
                    long bp=uint(opts.get("bp-per-cm"),"bp-per-cm");
                    rate=TskibdRate.constant(bp);
                    manifest.put("bp_per_cm",bp);
                }
                long window=uint(FollowupSupport.required(opts,"sample-window"),"sample-window");
                long chr=uint(opts.getOrDefault("chromosome","1"),"chromosome");
                double minimum=Double.parseDouble(FollowupSupport.required(opts,"min-cm"));
                if (!Double.isFinite(minimum) || minimum<0) throw new IOException("--min-cm must be finite and nonnegative");
                try (var ts=TskitTreeSequence.open(file);
                     var outFile=Files.newBufferedWriter(work.resolve("segments.ibd"));
                     var rows=VariantScoreAnalysis.output(work,"summary.tsv","chromosome","samples","sequence_length","marginal_trees",
                             "grid_trees","extra_site_trees","processed_trees","tracts","initial_placeholder_tracts")) {
                    var trees=new TskibdTrees(ts.marginalTables());
                    var calc=new TskibdSegments(trees,rate,window,minimum,outFile);
                    calc.extract();
                    rows.printRecord(chr,trees.samples,ts.sequenceLength(),calc.totalTrees,calc.gridTrees,calc.siteOnlyTrees,
                            calc.visited,calc.segments,calc.initialPlaceholderRows);
                    if (calc.visited<calc.totalTrees) warnings.add("Source sampling inspected "+calc.visited+" of "+calc.totalTrees
                            +" marginal trees. Uninspected trees can change or truncate tract boundaries; an integer-right tree ending on the sampling grid is skipped unless it contains a site.");
                    if (calc.initialPlaceholderRows>0) warnings.add("The original zero-initialized state emitted "+calc.initialPlaceholderRows
                            +" leading rows with placeholder Ancestor=0 before the first visited tree. Exclude these from biological interpretation.");
                    if (calc.fractional) warnings.add("Fractional breakpoints use nearest-integer window selection and truncated unsigned-base output boundaries, as in v0.0.2.");
                    if (calc.segments==0) warnings.add("No tract meets the strict length cutoff across the inspected marginal trees.");
                    manifest.put("trees_sha256",FollowupSupport.hash(file));
                    manifest.put("sample_window_bp",window);
                    manifest.put("min_cm_strict",minimum);
                    manifest.put("observed_tract_rows",calc.segments);
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage());
            return 2;
        }
    }

    private static long uint(String raw,String name) throws IOException {
        long x=Long.parseLong(raw);
        if (x<1 || x>0xffffffffL) throw new IOException("--"+name+" must be a positive unsigned 32-bit integer");
        return x;
    }
}
