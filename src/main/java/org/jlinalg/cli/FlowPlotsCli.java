/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class FlowPlotsCli {
    private FlowPlotsCli() {}
    private static final String HELP = """
            flow-plots alluvial --input paths.tsv --stages A,B,... [--order alphabetical|input] --out NEW
              Supply id, weight and named categorical stage columns.
            flow-plots chord --input edges.tsv [--sort default|asis|weight] [--gap DEG] [--big-gap DEG] --out NEW
              Supply id, source, target and positive weight. Repeated edges and self-links are retained.
            flow-plots links --input links.tsv --sectors bounds.tsv [--gap DEG] [--tracks bins.tsv] --out NEW
              Supply id, source, start1, end1, target, start2, end2. Bounds use sector, start, end.
              Each optional track row has track, sector, start, end, value. Use a common coordinate system.
            flow-plots circos --input links.txt --sectors karyotype.txt [--tracks values.txt] [--gap DEG] --out NEW
              Use Circos single-line or paired links, chr records and an optional histogram of supplied values.
              All modes render plot.svg and numerical tables locally. See docs/literature/flow-plots.md.
            Read WARNINGS.md. SKIP3 means restore a missing input. FAIL2 means fix data or options.
            Use a new directory on retry. See docs/literature/flow-plots.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            Set<String> options=switch (mode) {
                case "alluvial" -> Set.of("input","out","stages","order");
                case "chord" -> Set.of("input","out","sort","gap","big-gap");
                case "links","circos" -> Set.of("input","out","sectors","gap","tracks");
                default -> throw new IllegalArgumentException("Choose alluvial, chord, links or circos");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options);
            return VariantScoreAnalysis.execute("flow-plots",mode,opts,out,err,(dir,meta,warnings)->{
                Pin file=input(opts,"input");
                meta.put("input_sha256",file.sha256());
                if (mode.equals("alluvial")) AlluvialPlot.run(file.path(),dir,opts,meta,warnings);
                else ChordPlot.run(mode,file.path(),dir,opts,meta,warnings);
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See flow-plots --help.");
            return 2;
        }
    }
}
