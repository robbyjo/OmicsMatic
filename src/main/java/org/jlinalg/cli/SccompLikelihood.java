/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import jdistlib.math.MathFunctions;

/** Pointwise beta and beta-binomial densities on the source model's observation scale. */
final class SccompLikelihood {
    private record Identity(String chain, String draw, String sample, String group) {}

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String mode = options.getOrDefault("mode","counts");
        boolean counts = mode.equals("counts");
        if (!counts && !mode.equals("proportions")) throw new IOException("Choose --mode counts or proportions");
        var seen = new HashSet<Identity>();
        long masked = 0, included = 0, atBoundary = 0;
        try (var in = new NumbatTable(ExpansionHunterCli.input(options,"input",manifest),
                    "sample","cell_group","draw","mu","precision");
             var out = VariantScoreAnalysis.output(work,"log-likelihood.tsv","sample","cell_group","chain","draw","log_lik")) {
            if (counts) in.require("count","exposure"); else in.require("proportion");
            boolean hasChain = in.has("chain"), hasMask = in.has("included");
            for (CSVRecord row; (row=in.next())!=null;) {
                var id = new Identity(hasChain?SccompCli.label(row,"chain"):"1",SccompCli.label(row,"draw"),
                        SccompCli.label(row,"sample"),SccompCli.label(row,"cell_group"));
                if (!seen.add(id)) throw new IOException("Duplicate observation and draw at row " + row.getRecordNumber());
                if (hasMask) {
                    String mask = row.get("included").toLowerCase(Locale.ROOT);
                    if (Set.of("0","false").contains(mask)) { masked++; continue; }
                    if (!Set.of("1","true").contains(mask)) throw new IOException("included must be 0/1 or true/false");
                }
                double mu = NumbatTable.numeric(row.get("mu"),"mu",false);
                double precision = NumbatTable.numeric(row.get("precision"),"precision",false);
                double a = mu*precision, b = (1-mu)*precision;
                if (!(mu>0 && mu<1 && a>0 && b>0))
                    throw new IOException("Require 0 < mu < 1 and positive beta shape parameters at row " + row.getRecordNumber());
                double ll;
                if (counts) {
                    long n = NumbatTable.count(row,"exposure"), k = NumbatTable.count(row,"count");
                    if (k>n || n>Integer.MAX_VALUE) throw new IOException("Counts must be in [0,exposure] within the Stan integer range");
                    ll = MathFunctions.lchoose(n,k) + MathFunctions.lbeta(k+a,n-k+b) - MathFunctions.lbeta(a,b);
                } else {
                    double y = NumbatTable.numeric(row.get("proportion"),"proportion",false);
                    if (y<0 || y>1) throw new IOException("Observed proportions must be in [0,1]");
                    if (y==0 || y==1) atBoundary++;
                    ll = xlog(a-1,y) + xlog(b-1,1-y) - MathFunctions.lbeta(a,b);
                }
                if (Double.isNaN(ll)) throw new IOException("Undefined beta likelihood at row " + row.getRecordNumber());
                out.printRecord(id.sample,id.group,id.chain,id.draw,ll);
                included++;
            }
        }
        manifest.put("mode",mode); manifest.put("included",included); manifest.put("masked",masked);
        if (included==0) warnings.add("No observations remained. Review the supplied inclusion mask.");
        if (atBoundary>0) warnings.add(atBoundary+" observed proportions lie on a beta-density boundary. Inspect finite or infinite log densities before summing them.");
    }
    private static double xlog(double exponent,double value) {
        return exponent==0 ? 0 : exponent*Math.log(value);
    }
}
