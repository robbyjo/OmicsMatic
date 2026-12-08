/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ExpansionHunterDenovoCli {
    private ExpansionHunterDenovoCli() {}
    static final String HELP="""
        expansionhunter-denovo case-control-locus|case-control-motif --manifest TSV --multisample-profile JSON --out NEW
          --test-params normal|permute_N (default normal); locus --min-inrepeat-reads N or motif --min-inrepeat-read-pairs N (default 5).
        expansionhunter-denovo outlier-locus|outlier-motif --manifest TSV --multisample-profile JSON --out NEW
          Locus analyses accept --target-regions BED. Manifest rows are sample_id case|control profile_path.
          Native statistical workflows reproduce the v0.9.0 analyses, including its fixed seed of 42.
        expansionhunter-denovo intersect-ibd --candidates TSV --segments BED --out NEW
          Intersect discovery candidates with named family intervals. BED4 rows are retained separately.
        expansionhunter-denovo match-loci --loci LOCUS.tsv --truth MOTIF.bed [--confidence BED] [--window 600] --out NEW
          Match EHdn discovery calls to an eligible assembly truth set. BED4 contains contig, start, end, motif.
          Optional fifth truth column gives a unique ID. Use the same assembly throughout.
        """+ExpansionHunterDenovoOriginal.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];String[] rest=Arrays.copyOfRange(args,1,args.length);
        if(op.equals("original-profile") || op.equals("original-merge")) return ExpansionHunterDenovoOriginal.run(op,rest,out,err);
        try {
            var keys=new HashSet<>(Set.of("out"));
            switch(op) {
                case "intersect-ibd" -> keys.addAll(List.of("candidates","segments"));
                case "match-loci" -> keys.addAll(List.of("loci","truth","confidence","window"));
                case "case-control-locus","case-control-motif","outlier-locus","outlier-motif" -> {
                    keys.addAll(List.of("manifest","multisample-profile"));
                    if(op.endsWith("-locus")) keys.add("target-regions");
                    if(op.startsWith("case-control")) {
                        keys.add("test-params");
                        keys.add(op.endsWith("-locus")?"min-inrepeat-reads":"min-inrepeat-read-pairs");
                    }
                }
                default -> throw new IllegalArgumentException("Unknown EHdn operation "+op);
            }
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("expansionhunter-denovo",op,options,out,err,(work,metadata,warnings)->{
                switch(op) {
                    case "intersect-ibd" -> EhdnIntervals.intersect(options,work,metadata,warnings);
                    case "match-loci" -> EhdnBenchmark.run(options,work,metadata,warnings);
                    default -> EhdnCohort.run(op,options,work,metadata,warnings);
                }
            });
        } catch(IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See expansionhunter-denovo --help.");return 2;
        }
    }
}
