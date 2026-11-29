/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit whole trusted SCE, original classifier settings and optional score rule. */
final class ScDblFinderRequest {
    private ScDblFinderRequest() { }
    static final Set<String> OPTIONS=Set.of("dbr","dbr.sd","dbr.per1k","artificialDoublets","nfeatures","dims","k","nrounds","max_depth","iter","includePCs","propRandom","propMarkers","removeUnidentifiable","unident.th","multiSampleMode","processing","score","metric","verbose","threshold","aggregateFeatures");
    static Path path(Object x)throws IOException {
        String s=text(x);Path p=Path.of(s);
        if(s.isBlank()||!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute scDblFinder path required");
        return p;
    }
    static Map<?,?> read(Path p)throws IOException {var d=object(json(p,4_194_304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","input_sce_rds","clusters","samples","scdblfinder_arguments","score_criterion","random_seed","maximum_model_rows","maximum_numeric_bytes","maximum_cluster_products","process_limits");
        integer(d.get("schema_version"),1,1);
        if(!"DOUBLETS".equals(text(d.get("operation"))))throw new IOException("Explicit DOUBLETS operation required");
        if(!"1.23.4".equals(text(d.get("edition"))))throw new NextflowProcess.Unavailable("Unqualified scDblFinder edition; export setup or skip dependent analysis");
        MiloRequest.unixFile(d.get("runtime_binding"));MiloRequest.unixFile(d.get("input_sce_rds"));
        Object clusters=d.get("clusters"),samples=d.get("samples");
        if(clusters!=null&&!(clusters instanceof Boolean)&&!(clusters instanceof String))throw new IOException("clusters must be null, a boolean or an explicit SCE column name");
        if(clusters instanceof String s&&s.isBlank())throw new IOException("Nonblank original cluster column required");
        if(samples!=null&&(!(samples instanceof String s)||s.isBlank()))throw new IOException("samples must be null or a nonblank original SCE column name");
        var options=object(d.get("scdblfinder_arguments"));
        if(!OPTIONS.containsAll(options.keySet()))throw new NextflowProcess.Unavailable("Unqualified callback, known-doublet, ATAC or output argument; skip dependent analysis");
        for(var e:options.entrySet()){
            Object v=e.getValue();
            if(v instanceof List<?> a){
                if(!Set.of("nfeatures","k","includePCs").contains(e.getKey()))throw new IOException("Only explicit feature, neighborhood or PC vectors are supported");
                for(Object item:a){if(item==null||item instanceof List<?>||item instanceof Map<?,?>)throw new IOException("Complete flat vectors required; no missing-value removal");CellTypistRequest.scalar(item);}
            }else CellTypistRequest.scalar(v);
        }
        for(var fixed:Map.of("multiSampleMode","split","processing","default","score","xgb","metric","logloss").entrySet())
            if(options.containsKey(fixed.getKey())&&!fixed.getValue().equals(options.get(fixed.getKey())))throw new NextflowProcess.Unavailable("Unqualified original mode "+fixed.getKey()+"; the exact RNA xgb/default/split/logloss profile is required");
        if(options.containsKey("aggregateFeatures")&&!Boolean.FALSE.equals(options.get("aggregateFeatures")))throw new NextflowProcess.Unavailable("Feature aggregation requires separate qualification");
        if(options.containsKey("threshold")&&!Boolean.TRUE.equals(options.get("threshold")))throw new NextflowProcess.Unavailable("Complete original threshold/class output is required");
        var criterion=object(d.get("score_criterion"));keys(criterion,"mode","threshold");String mode=text(criterion.get("mode"));
        if(!Set.of("NONE","KEEP_BELOW","EXCLUDE_ABOVE").contains(mode))throw new IOException("Explicit NONE, KEEP_BELOW or EXCLUDE_ABOVE score criterion required");
        if(mode.equals("NONE")){if(criterion.get("threshold")!=null)throw new IOException("NONE has no declared cutoff");}
        else{double t=CellTypistRequest.number(criterion.get("threshold"));if(t<0||t>1)throw new IOException("Declared score criterion must be in [0,1]");}
        integer(d.get("random_seed"),0,Integer.MAX_VALUE);
        integer(d.get("maximum_model_rows"),1,10_000_000);
        integer(d.get("maximum_numeric_bytes"),8,2_000_000_000);
        integer(d.get("maximum_cluster_products"),1,100_000_000);
        limits(d);
    }
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {return CellTypistRequest.limits(d);}
}
