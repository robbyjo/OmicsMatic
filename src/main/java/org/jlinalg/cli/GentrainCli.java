/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class GentrainCli {
    private GentrainCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(GentrainQuality.HELP); out.print(GentrainCallRates.HELP); out.print(GentrainClusters.HELP); out.print(GentrainReview.HELP);
            return 0;
        }
        String op=args[0];
        try {
            var keys=switch(op) {
                case "qc" -> GentrainQuality.OPTIONS;
                case "clusters" -> GentrainClusters.OPTIONS;
                case "review" -> GentrainReview.OPTIONS;
                case "call-rates" -> GentrainCallRates.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown GenTrain operation "+op);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("gentrain",op,opts,out,err,(dir,manifest,warnings)->{
                switch(op) {
                    case "qc" -> GentrainQuality.run(opts,dir,manifest,warnings);
                    case "clusters" -> GentrainClusters.run(opts,dir,manifest,warnings);
                    case "review" -> GentrainReview.run(opts,dir,manifest,warnings);
                    case "call-rates" -> GentrainCallRates.run(opts,dir,manifest,warnings);
                    default -> throw new IllegalArgumentException(op);
                }
            });
        } catch (IllegalArgumentException invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See gentrain --help."); return 2;
        }
    }
}
