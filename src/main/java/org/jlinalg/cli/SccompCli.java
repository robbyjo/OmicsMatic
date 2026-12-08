/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class SccompCli {
    // C-locale dplyr orders character labels by Unicode scalar value.
    static final Comparator<String> LABEL_ORDER = (a,b) -> {
        int i=0,j=0;
        while (i<a.length() && j<b.length()) {
            int x=a.codePointAt(i),y=b.codePointAt(j);
            if (x!=y) return Integer.compare(x,y);
            i+=Character.charCount(x);j+=Character.charCount(y);
        }
        return Integer.compare(a.length()-i,b.length()-j);
    };
    static final String HELP = """
            sccomp prepare (--cells CELLS.tsv | --counts COUNTS.tsv) --out NEW
                [--sample-column sample] [--group-column cell_group] [--count-column count]
                [--cell-column barcode] [--covariates condition,line]
                Count cells by biological sample and group, complete absent pairs with zero, and retain sample covariates.
            sccomp posterior-test --draws DRAWS.tsv --out NEW [--threshold 0.1] [--false-positive-rate 0.05]
                [--contrasts CONTRASTS.tsv]
                Test composition or variability on sccomp 2.0.0 posterior draws. Required long columns:
                cell_group,parameter,component,draw,value. Optional chain. Composition beta tables also accepted.
                Linear contrasts: component,contrast,parameter,weight. Result includes median, interval, pH0 and FDR.
            sccomp likelihood --input OBSERVATIONS.tsv --out NEW [--mode counts|proportions]
                Evaluate the model's pointwise log likelihood given sample,cell_group,draw,mu,precision
                and either count/exposure or proportion. Optional chain and included mask.
            sccomp predict --coefficients DRAWS.tsv --design MATRIX.tsv --out NEW
                [--observed COUNTS.tsv] [--draw-output true|false]
                Compute fitted proportions for a supplied design and optional observed-minus-fitted residuals.
            """ + SccompOriginal.HELP;

    static String label(CSVRecord row,String field) throws IOException {
        String value = row.get(field);
        if (NumbatTable.missing(value)) throw new IOException("Missing " + field + " at row " + row.getRecordNumber());
        return value;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return SccompOriginal.run(op,rest,out,err);
        try {
            Set<String> keys=switch(op) {
                case "prepare" -> Set.of("cells","counts","sample-column","group-column","cell-column","count-column","covariates","out");
                case "posterior-test" -> Set.of("draws","contrasts","threshold","false-positive-rate","out");
                case "likelihood" -> Set.of("input","mode","out");
                case "predict" -> Set.of("coefficients","design","observed","draw-output","out");
                default -> throw new IllegalArgumentException("Unknown sccomp operation " + op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("sccomp",op,options,out,err,(work,manifest,warnings)->{
                switch(op) {
                    case "prepare" -> SccompPrepare.run(options,work,manifest,warnings);
                    case "posterior-test" -> SccompPosterior.run(options,work,manifest,warnings);
                    case "likelihood" -> SccompLikelihood.run(options,work,manifest,warnings);
                    case "predict" -> SccompPredict.run(options,work,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sccomp --help.");return 2;
        }
    }
}
