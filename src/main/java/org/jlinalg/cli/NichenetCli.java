/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class NichenetCli {
    private NichenetCli() {}
    static final String HELP="""
        nichenet expressed --expression GENES_BY_CELLS.tsv[.gz] --out NEW [--cells LIST --pct 0.1]
          Alternative sparse input: --matrix-mtx MTX --features TSV --barcodes TSV [--feature-key name|id].
          A gene meets the threshold if its fraction of selected cells with expression > 0 is >= pct.
        nichenet candidates --receiver EXPRESSED_GENES --lr-network TSV --out NEW
          Add --sender EXPRESSED_GENES and/or --enriched SENDER_MARKERS, --model TARGET_BY_LIGAND.tsv.gz.
          Eligible ligands use expressed receiver receptors, in their first qualifying network order.
        nichenet activity --model TARGET_BY_LIGAND.tsv[.gz] --geneset LIST --background LIST --ligands LIST --out NEW
          Optional --rank-by aupr_corrected|pearson|auroc|aupr --top-ligands N --top-targets N (default 250).
          Supply --receptors LIST --lr-network TSV --weighted-lr TSV together for weighted receptor links.
          Models have first header target, gene or empty and one column per ligand. Headerless lists have one
          case-sensitive identifier per line. Networks use from,to and the weighted network also has weight.
          Outputs include activities.tsv, response.tsv and target-links.tsv. Top-N includes cutoff ties.
        """+NichenetOriginal.HELP;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        var rest=Arrays.copyOfRange(args,1,args.length);String op=args[0];
        if(op.equals("original"))return NichenetOriginal.run(rest,out,err);
        if(rest.length==1 && rest[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var keys=switch(op) {
                case "activity" -> Set.of("model","geneset","background","ligands","out","rank-by","top-ligands","top-targets","receptors","lr-network","weighted-lr");
                case "candidates" -> Set.of("sender","receiver","lr-network","enriched","model","out");
                case "expressed" -> Set.of("expression","matrix-mtx","features","barcodes","feature-key","cells","pct","out");
                default -> throw new IllegalArgumentException("Unknown NicheNet command "+op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("NicheNet",op,options,out,err,(dir,m,warnings)->{
                switch(op) {
                    case "activity" -> NichenetAnalysis.activity(options,dir,m,warnings);
                    case "candidates" -> NichenetAnalysis.candidates(options,dir,m,warnings);
                    case "expressed" -> NichenetExpression.run(options,dir,m,warnings);
                    default -> throw new AssertionError(op);
                }
            });
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See nichenet --help.");return 2;}
    }
}
