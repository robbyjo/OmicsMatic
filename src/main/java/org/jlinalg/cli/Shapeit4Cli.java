/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class Shapeit4Cli {
    private Shapeit4Cli() { }
    static final String HELP = """
            shapeit4 phase-original --input TARGET.vcf.gz|BCF --region CHR[:START-END]
              --expected-version 4.1.2|4.1.3|4.1.x|4.2.2 --executable PATH --out NEW
              [--map FILE] [--reference PHASED.vcf.gz|BCF] [--scaffold FILE] [--seed N]
              [--threads N] [--sequencing true|false] [--use-ps ERROR] [--mcmc-iterations SCHEDULE]
              [--executable-sha256 SHA256] [--bcftools PATH] [--timeout SECONDS]
              Use release-compatible indexed inputs. The 4.1.2 and 4.1.3 builds share a banner;
              supply a verified exact build, or use 4.1.x with an explicit checksum for unresolved builds.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length>0 && args[0].equals("evaluate"))
            return Shapeit4Native.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if(args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP); out.print(Shapeit4JointInput.HELP); out.print(Shapeit4Native.HELP);
            return 0;
        }
        try {
            String op=args[0];
            String[] rest=Arrays.copyOfRange(args,1,args.length);
            if(op.equals("joint-input")) {
                var opts=FollowupSupport.options(rest,Shapeit4JointInput.OPTIONS);
                return VariantScoreAnalysis.execute("shapeit4",op,opts,out,err,
                        (dir,manifest,warnings)->Shapeit4JointInput.run(opts,dir,manifest,warnings));
            }
            if(!op.equals("phase-original")) throw new IllegalArgumentException("Unknown operation "+op);
            var opts=FollowupSupport.options(rest,Shapeit4Original.OPTIONS);
            return VariantScoreAnalysis.execute("shapeit4",op,opts,out,err,
                    (dir,manifest,warnings)->Shapeit4Original.run(opts,dir,manifest,warnings));
        } catch(IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See shapeit4 --help.");
            return 2;
        }
    }
}
