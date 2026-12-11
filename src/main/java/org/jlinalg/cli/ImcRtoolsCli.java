/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class ImcRtoolsCli {
    private ImcRtoolsCli() { }

    private static final Map<String,String> HELP = Map.of(
            "distances","--cells cells.tsv --target LABEL [--type-column cell_type] --out NEW",
            "dyads","--cells cells.tsv [--type-column cell_type] --out NEW",
            "neighbors","--cells cells.tsv --edges directed.tsv [--type-column cell_type] --out NEW",
            "graph","--cells cells.tsv [--max-distance 20] [--rscript /path/to/Rscript] --out NEW",
            "interactions","--cells cells.tsv --edges directed.tsv [--type-column cell_type] [--group-column image] [--iterations 1000] [--seed 221029] [--p-threshold 0.05] [--rscript /path/to/Rscript] --out NEW",
            "neighborhoods","--cells cells.tsv --edges directed.tsv [--type-column cell_type] [--centers 10] [--seed 220705] [--rscript /path/to/Rscript] --out NEW");

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args=Arrays.stream(raw).filter(s->!s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new);
        if (args.length==0 || Set.of("-h","--help","help").contains(args[0])) {
            out.println("imcrtools analyzes spatially resolved cells grouped by image. Operations:");
            for (String op:List.of("distances","dyads","neighbors","graph","interactions","neighborhoods"))
                out.println("  imcrtools "+op+" "+HELP.get(op));
            return 0;
        }
        String op=args[0];
        if (!HELP.containsKey(op)) { err.println("FAIL2. Unknown operation. See imcrtools --help."); return 2; }
        if (args.length==2 && Set.of("-h","--help","help").contains(args[1])) {
            out.println("imcrtools "+op+" "+HELP.get(op));
            out.println("Cells have cell_id,image,x,y and the requested label/group columns. Edge tables use from,to cell IDs. Inputs are tab separated.");
            return 0;
        }
        try {
            Set<String> allowed=switch (op) {
                case "distances" -> Set.of("cells","out","target","type-column");
                case "dyads" -> Set.of("cells","out","type-column");
                case "neighbors" -> Set.of("cells","out","edges","type-column");
                case "graph" -> Set.of("cells","out","max-distance","rscript");
                case "interactions" -> Set.of("cells","out","edges","type-column","group-column","iterations","seed","p-threshold","rscript");
                default -> Set.of("cells","out","edges","type-column","centers","seed","rscript");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("imcRtools",op,opts,out,err,(work,manifest,warnings)->{
                Path cells=Path.of(FollowupSupport.required(opts,"cells")).toAbsolutePath().normalize();
                manifest.put("cells_sha256",FollowupSupport.hash(cells));
                Path edges=null;
                if (allowed.contains("edges")) {
                    edges=Path.of(FollowupSupport.required(opts,"edges")).toAbsolutePath().normalize();
                    manifest.put("edges_sha256",FollowupSupport.hash(edges));
                }
                if (Set.of("graph","interactions","neighborhoods").contains(op)) {
                    ImcRtoolsRuntime.run(op,opts,cells,edges,work,manifest,warnings);
                } else {
                    ImcRtoolsCells data=ImcRtoolsCells.read(cells,opts.getOrDefault("type-column","cell_type"));
                    manifest.put("cells",data.rows.size());
                    manifest.put("images",data.images.size());
                    if (op.equals("neighbors")) data.neighbors(edges,work,manifest,warnings);
                    else if (op.equals("distances")) data.distances(FollowupSupport.required(opts,"target"),work,warnings);
                    else data.dyads(work,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See imcrtools "+op+" --help.");
            return 2;
        }
    }
}
