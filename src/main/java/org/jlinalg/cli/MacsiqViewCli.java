/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MacsiqViewCli {
    private MacsiqViewCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(MacsiqStitch.HELP);
            out.println(MacsiqDonut.HELP);
            return 0;
        }
        String operation=args[0];
        try {
            var keys=switch(operation) {
                case "stitch" -> MacsiqStitch.STITCH;
                case "fuse" -> MacsiqStitch.FUSE;
                case "measure" -> MacsiqDonut.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown MACS iQ View operation "+operation);
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("macsiqview",operation,options,out,err,(dir,manifest,warnings)->{
                if(operation.equals("measure")) MacsiqDonut.run(operation,options,dir,manifest,warnings);
                else MacsiqStitch.run(operation,options,dir,manifest,warnings);
            });
        } catch(IllegalArgumentException invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See macsiqview --help.");
            return 2;
        }
    }
}
