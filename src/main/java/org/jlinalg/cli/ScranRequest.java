/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole trusted SCE with explicit source operations and no inferred author design. */
final class ScranRequest {
    private ScranRequest() { }
    static final Set<String> MODEL=Set.of("equiweight","method","min.mean","parametric","lowess","density.weights","span","iterations","delta");
    static final Set<String> MARKERS=Set.of("test.type","pval.type","min.prop","full.stats","sorted","direction","lfc","std.lfc");
    static Map<?,?> read(Path file)throws IOException {var d=object(json(file,4_194_304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","input_sce_rds","assay","block_column","groups_column","design_columns","reduced_dimension","model_arguments","hvg_arguments","graph_arguments","marker_arguments","random_seed","maximum_cells","maximum_features","maximum_result_rows","maximum_numeric_bytes","process_limits");
        integer(d.get("schema_version"),1,1);
        String op=text(d.get("operation"));if(!Set.of("VARIANCE_HVG","SNN_GRAPH","MARKERS").contains(op))throw new IOException("Explicit VARIANCE_HVG, SNN_GRAPH or MARKERS operation required");
        if(!ScranRuntime.EDITIONS.contains(text(d.get("edition"))))throw new NextflowProcess.Unavailable("scran edition has no supplied exact runtime profile; use an explicit supported edition without substitution");
        for(String name:List.of("runtime_binding","input_sce_rds"))nonblank(d.get(name));
        for(String name:List.of("assay","block_column","groups_column","reduced_dimension"))if(d.get(name)!=null)nonblank(d.get(name));
        var design=strings(d.get("design_columns"));for(String name:design)nonblank(name);
        if(!design.isEmpty()&&d.get("block_column")!=null)throw new IOException("Original scran block and design are mutually exclusive; no design repair");
        var model=options(d.get("model_arguments"),MODEL);
        var markers=options(d.get("marker_arguments"),MARKERS);
        var graph=options(d.get("graph_arguments"),Set.of("k","type"));
        var hvg=object(d.get("hvg_arguments"));
        if(op.equals("VARIANCE_HVG")) {
            if(d.get("assay")==null||d.get("groups_column")!=null||d.get("reduced_dimension")!=null||!graph.isEmpty()||!markers.isEmpty())throw new IOException("Variance operation requires only its assay, optional block/design, model and HVG arguments");
            keys(hvg,"n","prop","var.threshold","fdr.threshold");
            if(hvg.get("n")!=null)integer(hvg.get("n"),Integer.MIN_VALUE,Integer.MAX_VALUE);
            for(String name:List.of("prop","var.threshold","fdr.threshold"))if(hvg.get(name)!=null)CellTypistRequest.number(hvg.get(name));
        } else if(!hvg.isEmpty())throw new IOException("Only VARIANCE_HVG accepts HVG options");
        if(op.equals("SNN_GRAPH")) {
            if(d.get("reduced_dimension")==null||d.get("assay")!=null||d.get("block_column")!=null||d.get("groups_column")!=null||!design.isEmpty()||!model.isEmpty()||!markers.isEmpty())throw new IOException("Graph operation requires a complete named reduction and graph arguments only");
            if(graph.containsKey("k"))integer(graph.get("k"),1,10_000_000);
            if(graph.containsKey("type")&&!Set.of("rank","number","jaccard").contains(text(graph.get("type"))))throw new IOException("Original rank, number or jaccard graph type required");
        } else if(!graph.isEmpty()||d.get("reduced_dimension")!=null)throw new IOException("Graph options require SNN_GRAPH");
        if(op.equals("MARKERS")) {
            if(d.get("assay")==null||d.get("groups_column")==null||!model.isEmpty())throw new IOException("Markers require explicit assay/groups and optional block/design");
            if(markers.containsKey("test.type")&&!Set.of("t","wilcox","binom").contains(text(markers.get("test.type"))))throw new IOException("Original t, wilcox or binom marker test required");
            if(markers.containsKey("direction")&&!Set.of("any","up","down").contains(text(markers.get("direction"))))throw new IOException("Explicit original marker direction required");
        } else if(!markers.isEmpty()||d.get("groups_column")!=null)throw new IOException("Marker arguments require MARKERS");
        integer(d.get("random_seed"),0,Integer.MAX_VALUE);
        integer(d.get("maximum_cells"),1,10_000_000);integer(d.get("maximum_features"),1,10_000_000);
        integer(d.get("maximum_result_rows"),1,100_000_000);integer(d.get("maximum_numeric_bytes"),8,2_000_000_000);
        limits(d);
    }
    static Map<?,?> options(Object value,Set<String> allowed)throws IOException {
        var map=object(value);
        if(!allowed.containsAll(map.keySet()))throw new NextflowProcess.Unavailable("Unqualified scran callback, subset or option; no silent argument removal: "+map.keySet());
        for(Object v:map.values())CellTypistRequest.scalar(v);return map;
    }
    static String nonblank(Object value)throws IOException {String s=text(value);if(s.isBlank()||s.chars().anyMatch(c->c<32||c==127))throw new IOException("Nonblank unchanged scran path/column name required");return s;}
    static Path path(Object value)throws IOException {return ScDblFinderRequest.path(value);}
    static NextflowProcess.Limits limits(Map<?,?> request)throws IOException {return CellTypistRequest.limits(request);}
}
