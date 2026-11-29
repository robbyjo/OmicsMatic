/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit source arguments; scientific defaults are left to the original source. */
final class CellTypistRequest {
    private CellTypistRequest(){ }
    static Map<?,?> read(Path p)throws IOException {var d=object(json(p,4194304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","query_h5ad","train_h5ad","model_pickle","training","annotation","maximum_array_bytes","maximum_working_bytes","maximum_products","process_limits");integer(d.get("schema_version"),1,1);
        String op=text(d.get("operation"));if(!Set.of("TRAIN_ANNOTATE","ANNOTATE").contains(op))throw new IOException("Unknown CellTypist operation");
        if(!Set.of("1.6.0","1.6.3").contains(text(d.get("edition"))))throw new NextflowProcess.Unavailable("Unqualified original CellTypist edition; dependent analysis skipped");
        for(String key:List.of("runtime_binding","query_h5ad","train_h5ad","model_pickle"))text(d.get(key));
        if(text(d.get("query_h5ad")).isEmpty()||text(d.get("runtime_binding")).isEmpty())throw new IOException("Complete query and runtime binding required");
        boolean train=op.equals("TRAIN_ANNOTATE");if(train!=!text(d.get("train_h5ad")).isEmpty()||train==!text(d.get("model_pickle")).isEmpty())throw new IOException("TRAIN_ANNOTATE requires whole training H5AD and no supplied model; ANNOTATE requires a trusted original model pickle and no training file");
        var t=object(d.get("training"));
        var allowed=Set.of("labels","with_mean","check_expression","C","solver","max_iter","n_jobs","use_SGD","alpha","mini_batch","batch_number","batch_size","epochs","balance_cell_type","feature_selection","top_genes","date","details","url","source","version","random_state","tol","fit_intercept","class_weight","penalty","l1_ratio");
        for(Object key:t.keySet()){if(!allowed.contains(key))throw new IOException("Unknown/unqualified original training argument: "+key);scalar(t.get(key));}
        if(train&&(text(t.get("labels")).isEmpty()))throw new IOException("Explicit original training label column required");
        if(!train&&!t.isEmpty())throw new IOException("ANNOTATE has no training arguments");
        var a=object(d.get("annotation"));keys(a,"mode","p_thres","majority_voting","min_prop","over_clustering_column","reference_column");
        if(!Set.of("best match","prob match").contains(text(a.get("mode"))))throw new IOException("Explicit original best match or prob match required");number(a.get("p_thres"));number(a.get("min_prop"));bool(a.get("majority_voting"));text(a.get("over_clustering_column"));text(a.get("reference_column"));
        if(!bool(a.get("majority_voting"))&&!text(a.get("over_clustering_column")).isEmpty())throw new IOException("Over-clustering column requires majority voting");
        integer(d.get("maximum_array_bytes"),8,1_000_000_000);integer(d.get("maximum_working_bytes"),8,1_000_000_000_000L);integer(d.get("maximum_products"),1,Long.MAX_VALUE);limits(d);
    }
    static void scalar(Object x)throws IOException {if(x==null||x instanceof String||x instanceof Boolean)return;number(x);}
    static double number(Object x)throws IOException {double v;if(x instanceof Number n)v=n.doubleValue();else if(x instanceof NextflowParameters.NumberToken n)v=Double.parseDouble(n.text());else throw new IOException("Finite numeric CellTypist argument required");if(!Double.isFinite(v))throw new IOException("Nonfinite CellTypist argument; no repair");return v;}
    static boolean bool(Object x)throws IOException {if(!(x instanceof Boolean b))throw new IOException("Boolean CellTypist argument required");return b;}
    static Path path(Object x)throws IOException {Path p=Path.of(text(x));if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute CellTypist input/output path required");return p;}
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {
        var c=object(d.get("process_limits"));keys(c,"wall_millis","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_millis");
        return new NextflowProcess.Limits(n(c,"wall_millis"),n(c,"address_space_bytes"),n(c,"cpu_seconds"),n(c,"file_bytes"),Math.toIntExact(n(c,"open_files")),n(c,"workspace_bytes"),Math.toIntExact(n(c,"file_count")),Math.toIntExact(n(c,"processes")),Math.toIntExact(n(c,"threads")),n(c,"sampled_rss_bytes"),Math.toIntExact(n(c,"monitor_millis")));
    }
    static long n(Map<?,?> m,String k)throws IOException {return integer(m.get(k),1,1_000_000_000_000L);}
}
