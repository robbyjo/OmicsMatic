/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.*;
import java.util.stream.Collectors;

public final class SaintExpressNativeCli {
    private SaintExpressNativeCli() {}

    public static final String HELP = """
        saintexpress score --interactions inter.dat --prey prey.dat --bait bait.dat --out NEW
            [--ncounts 100] [--ncontrols 100] [--frequency 0.5]
        Fit the 3.6.1 spectral-count model without a prey–prey network.
        Inputs are headerless tab-separated original SAINTexpress tables; the bait file declares test and control runs.
        list.txt uses source columns and two-decimal display. scores.tsv reports unrounded model values.
        Use score-original for the historical optimizer and optional network input.
        """;
    private static final String[] SOURCE_COLUMNS = {"Bait","Prey","PreyGene","Spec","SpecSum","AvgSpec","NumReplicates",
            "ctrlCounts","AvgP","MaxP","TopoAvgP","TopoMaxP","SaintScore","logOddsScore","FoldChange","BFDR","boosted_by"};

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("interactions","prey","bait","out","ncounts","ncontrols","frequency"));
            return VariantScoreAnalysis.execute("saintexpress","score",opts,out,err,(work,manifest,warnings) -> {
                Path interactions = Path.of(FollowupSupport.required(opts,"interactions"));
                Path prey = Path.of(FollowupSupport.required(opts,"prey"));
                Path bait = Path.of(FollowupSupport.required(opts,"bait"));
                int maxReps = Integer.parseInt(opts.getOrDefault("ncounts","100"));
                int maxControls = Integer.parseInt(opts.getOrDefault("ncontrols","100"));
                if (maxReps<1 || maxControls<1) throw new IOException("ncounts and ncontrols must be positive integers");
                double frequency = Double.parseDouble(opts.getOrDefault("frequency","0.5"));
                if (!(frequency>=0 && frequency<=1)) throw new IOException("frequency must be between zero and one");
                var data = SaintExpressNativeInputs.read(interactions,prey,bait);
                var fit = SaintExpressNativeModel.fit(data,maxReps,maxControls);
                if (data.repeatedCells()>0) warnings.add("The final count was used for " + data.repeatedCells() + " repeated run/prey entries.");
                if (!fit.converged()) warnings.add("ICM reached its 15-iteration limit. Inspect the fitted probabilities.");
                if (data.pairs().isEmpty()) warnings.add("No test bait–prey entries were supplied. Output contains only headers.");
                if (opts.containsKey("frequency")) warnings.add("Frequency does not alter the no-network scores in release 3.6.1.");
                warnings.add("The native fit uses a scalar specialization of the release's bounded COBYLA search. Use score-original to resolve classifications near a decision threshold with the distributed optimizer.");
                var decimal = new DecimalFormat("0.00",DecimalFormatSymbols.getInstance(Locale.ROOT));
                int nonfinite = 0;
                try (var published = VariantScoreAnalysis.output(work,"list.txt",SOURCE_COLUMNS);
                     var full = VariantScoreAnalysis.output(work,"scores.tsv","Bait","Prey","AvgP","MaxP","SaintScore","logOddsScore","FoldChange","BFDR")) {
                    for (int i=0; i<data.pairs().size(); i++) {
                        var pair = data.pairs().get(i);
                        var estimate = fit.scores().get(i);
                        String id = data.preyIds().get(pair.preyIndex());
                        int sum = Arrays.stream(pair.counts()).sum();
                        String avg = decimal.format(estimate.avg()), max = decimal.format(estimate.max());
                        String odds = format(estimate.minLogOdds(),decimal);
                        if (!Double.isFinite(estimate.minLogOdds())) nonfinite++;
                        published.printRecord(pair.bait(),id,data.preyGenes().get(pair.preyIndex()),joined(pair.counts()),sum,
                                decimal.format((double)sum/pair.counts().length),pair.counts().length,joined(data.controls()[pair.preyIndex()]),
                                avg,max,avg,max,avg,odds,decimal.format(estimate.fold()),decimal.format(estimate.bfdr()),"");
                        full.printRecord(pair.bait(),id,estimate.avg(),estimate.max(),estimate.avg(),estimate.minLogOdds(),estimate.fold(),estimate.bfdr());
                    }
                }
                if (nonfinite>0) warnings.add(nonfinite + " minimum log-odds values are infinite after exponentiation at machine precision.");
                manifest.put("interactions_sha256",FollowupSupport.hash(interactions));
                manifest.put("prey_sha256",FollowupSupport.hash(prey));
                manifest.put("bait_sha256",FollowupSupport.hash(bait));
                manifest.put("model","SAINTexpress 3.6.1 ordinary spectral-count generalized-Poisson model");
                manifest.put("prior_optimizer","scalar bounded COBYLA trust-region, likelihood tolerance 1e-4, at most 100 evaluations");
                manifest.put("log_prior_odds",fit.logPriorOdds());
                manifest.put("iterations",fit.iterations());
                manifest.put("converged",fit.converged());
                manifest.put("observed_test_pairs",data.pairs().size());
                manifest.put("ncounts",maxReps);
                manifest.put("ncontrols",maxControls);
                manifest.put("frequency",frequency);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See saintexpress score --help.");
            return 2;
        }
    }

    private static String joined(int[] counts) {
        return Arrays.stream(counts).mapToObj(Integer::toString).collect(Collectors.joining("|"));
    }

    private static String format(double value, DecimalFormat decimal) {
        if (Double.isFinite(value)) return decimal.format(value);
        return value>0 ? "inf" : "-inf";
    }
}
