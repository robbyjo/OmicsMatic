/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class HornetRemapCli {
    private HornetRemapCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HornetRemapExtract.HELP);out.print(HornetRemapAlign.HELP);
            out.print(HornetRemapFilter.HELP);out.print(HornetRemapFinish.HELP);return 0;
        }
        String op=args[0];
        try {
            var allowed=switch(op) {
                case "extract" -> HornetRemapExtract.OPTIONS;
                case "align" -> HornetRemapAlign.OPTIONS;
                case "filter" -> HornetRemapFilter.OPTIONS;
                case "finish" -> HornetRemapFinish.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown Hornet operation "+op);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("hornet-remap",op,opts,out,err,(dir,manifest,warnings)->{
                switch(op) {
                    case "extract" -> HornetRemapExtract.run(opts,dir,manifest,warnings);
                    case "align" -> HornetRemapAlign.run(opts,dir,manifest,warnings);
                    case "filter" -> HornetRemapFilter.run(opts,dir,manifest,warnings);
                    case "finish" -> HornetRemapFinish.run(opts,dir,manifest,warnings);
                }
            });
        } catch(IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See hornet-remap --help.");return 2;
        }
    }
}
