/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

public final class RannNativeCli {
    private RannNativeCli() {}

    public static final String HELP = """
        rann nn2 --data DATA.tsv [--query QUERY.tsv] [--k N] [--treetype kd|bd]
            [--searchtype standard|priority|radius] [--eps E] [--radius R] --out NEW
        Use an id column followed by finite numeric coordinate columns in the same order in both files.
        Defaults: query=data (self included), k=min(10,data rows), kd, standard, eps=0, radius=0.
        neighbors.tsv gives query_id, rank, index, neighbor_id, distance; indices and ranks are 1-based.
        An unfilled radius rank has index 0, neighbor_id NA, and distance sqrt(Double.MAX_VALUE).
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("data","query","k","treetype","searchtype",
                    "tree","search","eps","radius","out"));
            return VariantScoreAnalysis.execute("rann","nn2",options,out,err,(work, manifest, warnings) -> {
                Path dataPath = Path.of(FollowupSupport.required(options,"data"));
                Path queryPath = options.containsKey("query") ? Path.of(options.get("query")) : dataPath;
                RannInputs.Matrix data = RannInputs.read(dataPath);
                boolean same = Files.isSameFile(dataPath,queryPath);
                RannInputs.Matrix query = same ? data : RannInputs.read(queryPath);
                if (!data.axes().equals(query.axes()))
                    throw new IOException("Query and data coordinate columns must have the same names and order");
                int k = Integer.parseInt(options.getOrDefault("k", Integer.toString(Math.min(10,data.ids().size()))));
                if (k < 1 || k > data.ids().size()) throw new IOException("k must be between 1 and the number of data points");
                String tree = option(options,"treetype","tree","kd");
                if (!tree.equals("kd") && !tree.equals("bd")) throw new IOException("Use --treetype kd or bd");
                if (tree.equals("bd")) RannInputs.checkBdCoordinates(data);
                String type = option(options,"searchtype","search","standard");
                RannTree.Search search = switch (type) {
                    case "standard" -> RannTree.Search.STANDARD;
                    case "priority" -> RannTree.Search.PRIORITY;
                    case "radius" -> RannTree.Search.RADIUS;
                    default -> throw new IOException("Use --searchtype standard, priority, or radius");
                };
                double eps = nonnegative(options,"eps"), radius = nonnegative(options,"radius");
                if (options.containsKey("radius") && search != RannTree.Search.RADIUS)
                    warnings.add("The radius option is used only with --searchtype radius.");
                RannTree index = new RannTree(data.points(), tree.equals("bd"));
                long missing = 0;
                try (var table = VariantScoreAnalysis.output(work,"neighbors.tsv","query_id","rank","index","neighbor_id","distance")) {
                    for (int i=0; i<query.ids().size(); i++) {
                        var hits = index.nearest(query.points()[i], k, search, eps, radius);
                        for (int rank=0; rank<k; rank++) {
                            int idx = hits.indices()[rank];
                            if (idx==0) missing++;
                            table.printRecord(query.ids().get(i),rank+1,idx,idx==0 ? "NA" : data.ids().get(idx-1),
                                    Math.sqrt(hits.squaredDistances()[rank]));
                        }
                    }
                }
                if (missing>0) warnings.add(missing+" ranks have no neighbor within the specified search; index 0 is the RANN sentinel.");
                manifest.put("data_sha256",FollowupSupport.hash(dataPath));
                manifest.put("query_sha256",same ? manifest.get("data_sha256") : FollowupSupport.hash(queryPath));
                manifest.put("data_rows",data.ids().size());
                manifest.put("query_rows",query.ids().size());
                manifest.put("coordinate_columns",data.axes());
                manifest.put("self_query",same);
                manifest.put("treetype",tree);
                manifest.put("searchtype",type);
                manifest.put("k",k);
                manifest.put("eps",eps);
                manifest.put("radius",radius);
                manifest.put("unfilled_ranks",missing);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See rann nn2 --help.");
            return 2;
        }
    }

    private static String option(Map<String,String> opts, String name, String alias, String fallback) throws IOException {
        if (opts.containsKey(name) && opts.containsKey(alias))
            throw new IOException("Supply only one of --"+name+" and --"+alias);
        return opts.getOrDefault(name,opts.getOrDefault(alias,fallback));
    }

    private static double nonnegative(Map<String,String> opts, String name) throws IOException {
        double x = Double.parseDouble(opts.getOrDefault(name,"0"));
        if (x < 0 || !Double.isFinite(x) || !Double.isFinite(x*x))
            throw new IOException("--"+name+" must be finite and nonnegative with a representable squared value");
        return x;
    }
}
