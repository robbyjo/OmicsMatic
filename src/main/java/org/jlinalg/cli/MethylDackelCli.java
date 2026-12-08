/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;

final class MethylDackelCli {
    static final String HELP="""
            methyldackel merge-context --reference indexed.fa --calls single-cytosine.bedGraph[.gz] --out NEW
                Combines symmetric CpG/CHG counts using the reference. Writes merged.bedGraph in MethylDackel emission order.
            methyldackel regions --calls six-column.bedGraph[.gz] --regions intervals.bed[.gz] --out NEW [--min-depth 1]
                Writes regions.tsv with counts, pooled fraction, mean site fraction and mean reported bedGraph percent.
                Coordinates are zero-based half-open. Thresholds are inclusive. For depth >30, specify --min-depth 31.
            """+MethylDackelPerRead.HELP+MethylDackelOriginal.HELP;
    private MethylDackelCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("-h","--help","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("per-read")) return MethylDackelPerRead.run(rest,out,err);
        if (Set.of("original-extract","original-merge-context","original-mbias","original-per-read").contains(op))
            return MethylDackelOriginal.run(op,rest,out,err);
        boolean merge=op.equals("merge-context");
        if (!merge && !op.equals("regions")) {err.println("FAIL2. Unknown MethylDackel operation. See methyldackel --help.");return 2;}
        try {
            var opts=FollowupSupport.options(rest,merge?Set.of("calls","reference","out"):Set.of("calls","regions","min-depth","out"));
            return VariantScoreAnalysis.execute("MethylDackel",op,opts,out,err,(work,manifest,warnings)->{
                Path calls=Path.of(FollowupSupport.required(opts,"calls"));
                manifest.put("calls_sha256",FollowupSupport.hash(calls));
                if (merge) {
                    Path ref=Path.of(FollowupSupport.required(opts,"reference"));
                    manifest.put("fasta_sha256",FollowupSupport.hash(ref));
                    manifest.put("merge_statistics",MethylDackelCounts.merge(calls,ref,work,manifest,warnings));
                } else {
                    Path bed=Path.of(FollowupSupport.required(opts,"regions"));
                    long min=Long.parseLong(opts.getOrDefault("min-depth","1"));
                    if (min<1) throw new IllegalArgumentException("--min-depth must be a positive integer");
                    manifest.put("regions_sha256",FollowupSupport.hash(bed));manifest.put("min_depth",min);
                    manifest.put("region_statistics",MethylDackelCounts.regions(calls,bed,min,work,warnings));
                }
            });
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See methyldackel --help.");return 2;}
    }
}
