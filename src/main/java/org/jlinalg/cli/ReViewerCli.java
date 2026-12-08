/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class ReViewerCli {
    private ReViewerCli() {}
    static final String HELP = """
        reviewer pileup-summary --svg PILEUP.svg --out NEW
          Read an original REViewer v0.2.7 SVG. Export displayed repeat units, allele depths,
          per-base unique/ambiguous fragment support, and gray mismatch/soft-clip evidence.
        reviewer graph-evidence --reads GRAPH.bam --locus ID --out NEW
          Inspect ExpansionHunter XG alignments by node, repeat visit and query position.
          Use the graph BAMlet for a single sample. Node evidence precedes haplotype assignment.
        reviewer review-verdicts --input TABLE.tsv --out NEW
          Compare analyst votes, PCR and ExpansionHunter categories using the methods paper's rubric.
        """ + ReViewerOriginal.HELP;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return ReViewerOriginal.run(op,rest,out,err);
        try {
            Set<String> keys=switch(op) {
                case "pileup-summary" -> Set.of("svg","out");
                case "graph-evidence" -> Set.of("reads","locus","out");
                case "review-verdicts" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Unknown REViewer operation "+op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("reviewer",op,options,out,err,(work,meta,warnings)->{
                switch (op) {
                    case "pileup-summary" -> ReViewerPileup.run(options,work,meta,warnings);
                    case "graph-evidence" -> ReViewerGraph.run(options,work,meta,warnings);
                    case "review-verdicts" -> ReViewerVerdicts.run(options,work,meta,warnings);
                    default -> throw new AssertionError(op);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See reviewer --help.");return 2;
        }
    }
}
