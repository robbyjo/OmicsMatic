/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class StudyPlotCli {
    private StudyPlotCli() {}
    private static final String HELP = """
            study-plot locus --input A.tsv --second B.tsv --out NEW [--lead ID] [--ld LD.tsv]
                [--profile standard|figure5f] [--title1 NAME] [--title2 NAME] [--id1 COL] [--id2 COL] [--value1 COL] [--value2 COL]
                [--metric1 p|z|logp] [--metric2 p|z|logp]
              Join exact id or rsid values. Use p or pval by default, signed z or nonnegative -log10(P)
              with --metric1 and --metric2. Include chr and pos for a single region in either file.
              LD columns are SNP_A, SNP_B and R2. The lead must occur in both files.
              Check matched.tsv, exclusions.tsv and plot.svg. This display does not test colocalization.
            study-plot upset --input membership.tsv --out NEW [--sets A,B,...] [--limit 40]
                [--order frequency|degree|ggupset-degree-reverse]
              Supply unique id and 2 to 30 columns of 0/1 membership. Review sets.tsv,
              intersections.tsv, members.tsv and plot.svg. Limits affect display only.
            Read WARNINGS.md. SKIP3 means restore a missing input. FAIL2 means fix data or options.
            Use a new directory on retry. See docs/literature/study-plot.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            Set<String> options=switch (mode) {
                case "locus" -> Set.of("input","second","out","metric1","metric2","id1","id2",
                        "value1","value2","profile","lead","ld","title1","title2");
                case "upset" -> Set.of("input","out","sets","limit","order");
                default -> throw new IllegalArgumentException("Choose locus or upset");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options);
            return VariantScoreAnalysis.execute("study-plot",mode,opts,out,err,(dir,meta,warnings)->{
                Pin file=input(opts,"input");
                meta.put("input_sha256",file.sha256());
                if (mode.equals("upset")) SetOverlap.run(file.path(),dir,opts,meta,warnings);
                else LocusComparePlot.run(file.path(),dir,opts,meta,warnings);
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See study-plot --help.");
            return 2;
        }
    }
}
