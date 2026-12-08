/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class TissueCli {
    private TissueCli() {}
    static final String HELP="""
        tissue intervals --predicted TSV --observed TSV --calibration-genes FILE --graph EDGES --out NEW
          Supply out-of-fold predictions for calibration genes alongside target predictions. Matrices
          use cell_id then unique gene names. Graph columns: cell_id,neighbor,weight (directed, with diagonal).
          Alternatively use --coordinates XY.tsv with cell_id,x,y. Default fixed_radius with 15 neighbors;
          --graph-method fixed|fixed_radius, --neighbors N, --radius R. Supplied edges preserve graph ties.
          --release p009|1.0.1 (default 1.0.1); --weight exp_cos|spatial_connectivities or uniform (P009);
          --alpha .33 --symmetric true --add-one true; P009 accepts --mean-normalized true;
          1.0.1 accepts --weight-n-pc 10 or none. For grouping supply --groups TSV, or
          --grouping none|kmeans_gene_cell --k N|auto --k2 N|auto --n-pc N|none --n-pc2 N|none.
          --seed 444 or --rng-state FILE restores the P009 grouping PCA stream.
          --long true additionally writes a labeled interval table, including available measured values.
        tissue graph --coordinates XY.tsv --neighbors 15 --out NEW [--graph-method fixed_radius --radius R]
        """+TissueMi.HELP+TissueCrossFit.HELP+TissueEvaluate.HELP+TissueConcordantDe.HELP+TissueOriginal.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return TissueOriginal.run(op,rest,out,err);
        if (rest.length==1 && rest[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var keys=switch(op) {
                case "intervals" -> Set.of("predicted","observed","calibration-genes","graph","coordinates","graph-method",
                        "neighbors","radius","release","weight","alpha","symmetric","add-one","mean-normalized","weight-n-pc",
                        "groups","grouping","k","k2","n-pc","n-pc2","seed","rng-state","long","out");
                case "graph" -> Set.of("coordinates","neighbors","radius","graph-method","out");
                case "mi-ttest" -> Set.of("predicted","fit","conditions","out","group1","group2","n-imputations","symmetric","seed","rng-state");
                case "predict-spage" -> Set.of("reference","spatial","targets","calibration-genes","n-pv","folds","seed","initial-seed","initial-rng-state","out");
                case "evaluate" -> Set.of("intervals","out");
                case "concordant-de" -> Set.of("input","out","alpha");
                default -> throw new IllegalArgumentException("Unknown TISSUE operation "+op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("TISSUE",op,options,out,err,(dir,manifest,warnings)->{
                switch(op) {
                    case "mi-ttest" -> TissueMi.run(options,dir,manifest,warnings);
                    case "predict-spage" -> TissueCrossFit.run(options,dir,manifest,warnings);
                    case "graph" -> TissueAnalysis.graphOnly(options,dir,manifest,warnings);
                    case "intervals" -> TissueAnalysis.run(options,dir,manifest,warnings);
                    case "concordant-de" -> TissueConcordantDe.run(options,dir,manifest,warnings);
                    case "evaluate" -> TissueEvaluate.run(options,dir,manifest,warnings);
                    default -> throw new IllegalArgumentException(op);
                }
            });
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See tissue --help.");return 2;}
    }
}
