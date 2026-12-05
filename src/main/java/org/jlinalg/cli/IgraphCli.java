/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class IgraphCli {
    private IgraphCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("louvain"))
            return IgraphLouvainCli.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print("""
                igraph incidence --matrix M.tsv --mode weighted|binary --out NEW_DIR
                    [--directed false|true] [--direction out|in|all] [--min-weight W] [--threshold inclusive|strict]
                igraph edges --edges E.tsv --directed true|false --out NEW_DIR [--vertices V.tsv]
                    [--loops true|false] [--bipartite true|false] [--min-weight W --weight-field weight]
                igraph louvain --help
                Matrix first column: name. Edge columns: from, to, then attributes. Vertex columns: name, then attributes.
                UTF-8 escaped TSV; .gz inputs accepted. Weights are finite. Results: vertices.tsv, edges.tsv, degree.tsv.
                All degree columns are unweighted. Help and source-specific behavior: docs/literature/igraph/NATIVE.md.
                """);
            return 0;
        }
        try {
            boolean incidence=args[0].equals("incidence");
            if (!incidence && !args[0].equals("edges")) throw new IllegalArgumentException("Use edges, incidence or louvain");
            Set<String> allowed=new HashSet<>(Set.of("directed","loops","out","min-weight","threshold"));
            allowed.addAll(incidence ? Set.of("matrix","mode","direction") : Set.of("edges","vertices","bipartite","weight-field"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            if(!incidence) FollowupSupport.required(options,"directed");
            boolean directed=FollowupSupport.bool(options,"directed",false), loops=FollowupSupport.bool(options,"loops",true);
            String threshold=options.getOrDefault("threshold","inclusive");
            if (!Set.of("inclusive","strict").contains(threshold)) throw new IllegalArgumentException("Use inclusive or strict threshold");
            Double minimum=options.containsKey("min-weight") ? Double.valueOf(options.get("min-weight")) : null;
            if (minimum!=null && !Double.isFinite(minimum)) throw new IllegalArgumentException("Supply a finite --min-weight");
            if (minimum==null && (options.containsKey("threshold") || options.containsKey("weight-field")))
                throw new IllegalArgumentException("Supply --min-weight with a threshold comparison or named weight field");
            String direction=options.getOrDefault("direction","all");
            if (!Set.of("in","out","all").contains(direction)) throw new IllegalArgumentException("Use in, out or all for --direction");
            String mode=incidence ? FollowupSupport.required(options,"mode") : "";
            if (incidence && !Set.of("binary","weighted").contains(mode)) throw new IllegalArgumentException("Use --mode binary or weighted");
            String inputKey=incidence ? "matrix" : "edges";
            Path input=Path.of(FollowupSupport.required(options,inputKey));
            Path vertices=options.containsKey("vertices") ? Path.of(FollowupSupport.required(options,"vertices")) : null;
            boolean bipartite=FollowupSupport.bool(options,"bipartite",false);
            for(Path path:vertices==null ? List.of(input) : List.of(input,vertices)) {
                if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
                    err.println("SKIP3 igraph input unavailable. Supply a readable local table and rerun: "+path);
                    return 3;
                }
            }
            FollowupSupport.transaction(options,"igraph-"+args[0],(dest,manifest) -> {
                if (vertices!=null) manifest.put("vertex_table_sha256",FollowupSupport.hash(vertices));
                IgraphConstructors.Stats stats=incidence
                        ? IgraphConstructors.incidence(input,mode.equals("weighted"),directed,direction,loops,minimum,threshold.equals("inclusive"),dest)
                        : IgraphConstructors.edges(input,vertices,directed,loops,bipartite,minimum,
                                    threshold.equals("inclusive"),options.getOrDefault("weight-field","weight"),dest);
                manifest.put("upstream_scope",incidence?"igraph 1.2.7 labeled dense incidence":"igraph 2.0.3 and 2.1.4 graph_from_data_frame");
                manifest.put("directed",directed);
                manifest.put("loops_in_degree",loops);
                manifest.put("vertex_count",stats.vertices());
                manifest.put("edge_count",stats.edges());
                manifest.put("isolates",stats.isolates());
                if(!stats.warnings().isEmpty()) {
                    String notes=String.join("\n",stats.warnings())+"\n";
                    Files.writeString(dest.resolve("WARNINGS.md"),notes);
                    err.print("WARNING "+notes);
                }
            });
            out.println("Wrote igraph vertices, edges and degrees to "+options.get("out"));
            return 0;
        } catch(AccessDeniedException e) {
            err.println("SKIP3 igraph access denied. Supply readable inputs and a writable output directory. "+e.getMessage());
            return 3;
        } catch(Exception e) {
            err.println("FAIL2 igraph graph construction failed. Check inputs and options, then rerun in a new directory. "+e.getMessage());
            return 2;
        }
    }
}
