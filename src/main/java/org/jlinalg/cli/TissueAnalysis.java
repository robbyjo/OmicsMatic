/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class TissueAnalysis {
    private TissueAnalysis() {}
    private static TissueGraph.Graph graph(Map<String,String> o,List<String> cells,Map<String,Object> m,List<String> warnings) throws IOException {
        if (o.containsKey("graph")==o.containsKey("coordinates")) throw new IOException("Supply exactly one of --graph or --coordinates");
        TissueGraph.Graph result;
        if (o.containsKey("graph")) {
            if (o.containsKey("neighbors") || o.containsKey("radius") || o.containsKey("graph-method"))
                throw new IOException("Graph construction options apply to --coordinates");
            result=TissueGraph.read(SpageCli.input(o,"graph",m),cells);
        } else {
            var xy=TissueTables.align(SpageCli.input(o,"coordinates",m),cells,List.of("x","y"));
            int k=FollowupSupport.integer(o,"neighbors",15,1,Integer.MAX_VALUE);
            double radius=o.containsKey("radius")?FollowupSupport.number(o,"radius",0):Double.NaN;
            String method=o.getOrDefault("graph-method","fixed_radius");
            result=TissueGraph.build(xy,k,method,radius);m.put("graph_method",method);m.put("neighbors",k);
            if (Double.isFinite(result.radius())) m.put("radius",result.radius());
        }
        m.put("directed_edges",result.rows().stream().mapToLong(List::size).sum());m.put("neighbor_boundary_ties",result.ties());
        if (result.ties()>0) warnings.add(result.ties()+" cells tied at the spatial neighbor cutoff. For exact historical membership supply the saved --graph.");
        return result;
    }
    static void graphOnly(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        Path coords=Path.of(FollowupSupport.required(o,"coordinates"));
        if (!SpageMatrix.header(coords).containsAll(List.of("x","y"))) throw new IOException("Expected x and y coordinate columns");
        var cells=SpageMatrix.read(coords,List.of("x","y")).cells();
        var graph=graph(o,cells,m,warnings);
        try (var f=VariantScoreAnalysis.output(dir,"graph.tsv","cell_id","neighbor","weight","distance")) {
            for (int i=0;i<cells.size();i++) for (var e:graph.rows().get(i)) f.printRecord(cells.get(i),cells.get(e.to()),e.weight(),e.distance());
        }
    }
    static int pcs(Map<String,String> options,String key,int fallback) throws IOException {
        String text=options.get(key);
        if (text==null) return fallback;
        if (text.equals("none")) return 0;
        int value=Integer.parseInt(text);
        if (value<1) throw new IOException("--"+key+" must be a positive component count or none");
        return value;
    }

    static void run(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String release=o.getOrDefault("release","1.0.1");
        if (!Set.of("p009","1.0.1").contains(release)) throw new IOException("Choose --release p009 or 1.0.1");
        boolean old=release.equals("p009");
        String weight=o.getOrDefault("weight",old?"uniform":"exp_cos");
        double alpha=FollowupSupport.number(o,"alpha",.33);
        if (!(alpha>0 && alpha<1)) throw new IOException("--alpha must be strictly between zero and one");
        boolean symmetric=FollowupSupport.bool(o,"symmetric",true),addOne=FollowupSupport.bool(o,"add-one",true);
        boolean norm=FollowupSupport.bool(o,"mean-normalized",false);
        var predicted=TissueTables.read(SpageCli.input(o,"predicted",manifest));
        var observedPath=SpageCli.input(o,"observed",manifest);
        var names=SpageCli.genes(SpageCli.input(o,"calibration-genes",manifest));
        var cols=TissueTables.index(predicted.genes());
        for (String g:names) if (!cols.containsKey(g)) throw new IOException("No out-of-fold prediction column for calibration gene "+g);
        int[] calib=names.stream().mapToInt(cols::get).toArray();
        double[][] observed=TissueTables.align(observedPath,predicted.cells(),names);
        var graph=graph(o,predicted.cells(),manifest,warnings);
        if (o.containsKey("weight-n-pc") && (old || !weight.equals("exp_cos")))
            throw new IOException("--weight-n-pc applies to release 1.0.1 exp_cos weights");
        int weightPcs=!old && weight.equals("exp_cos")?pcs(o,"weight-n-pc",10):0;
        var g=predicted.values();
        double[][] cosine=weightPcs==0?g:TissueGrouping.features(g,weightPcs,new SpageRandomState(444));
        var scale=TissueCalibration.variability(g,graph,weight,old,norm,addOne,cosine);
        double[][] groups;
        if (o.containsKey("groups")) {
            for (String supplied:List.of("grouping","k","k2","n-pc","n-pc2","seed","rng-state"))
                if (o.containsKey(supplied)) throw new IOException("--"+supplied+" cannot change supplied group assignments");
            groups=TissueTables.align(SpageCli.input(o,"groups",manifest),predicted.cells(),predicted.genes());
            manifest.put("grouping","supplied");
        } else {
            String method=o.getOrDefault("grouping",o.containsKey("k") || o.containsKey("k2")?"kmeans_gene_cell":"none");
            if (o.containsKey("rng-state") && o.containsKey("seed")) throw new IOException("Supply either --rng-state or --seed");
            SpageRandomState random=o.containsKey("rng-state")?SpageRandomState.read(SpageCli.input(o,"rng-state",manifest)):
                    new SpageRandomState(Long.parseLong(o.getOrDefault("seed","444")));
            var group=TissueGrouping.group(g,old,method,o.getOrDefault("k","auto"),o.getOrDefault("k2","auto"),
                    pcs(o,"n-pc",0),pcs(o,"n-pc2",0),random);
            groups=group.labels();manifest.put("grouping",method);
            manifest.put("gene_clusters",group.geneClusters());manifest.put("cell_clusters",group.cellClusters());
        }
        var fit=TissueCalibration.intervals(g,observed,calib,scale,groups,alpha,symmetric);
        var cells=predicted.cells();var genes=predicted.genes();
        TissueTables.write(dir,"variability.tsv",cells,genes,scale);
        TissueTables.write(dir,"scores.tsv",cells,names,fit.scores());
        TissueTables.write(dir,"residuals.tsv",cells,names,fit.residuals());
        TissueTables.write(dir,"groups.tsv",cells,genes,groups);
        TissueTables.write(dir,"lower.tsv",cells,genes,fit.lower());
        TissueTables.write(dir,"upper.tsv",cells,genes,fit.upper());
        try (var out=VariantScoreAnalysis.output(dir,"thresholds.tsv","group","low_scores","high_scores","pooled","q_low","q_high")) {
            for (var th:fit.thresholds().values()) out.printRecord(th.group(),th.lowCount(),th.highCount(),th.pooled(),
                    TissueTables.value(th.low()),TissueTables.value(th.high()));
        }
        long pooled=fit.thresholds().values().stream().filter(TissueCalibration.Threshold::pooled).count();
        if (pooled>0) warnings.add(pooled+" groups used pooled calibration because fewer than 100 eligible scores were available locally in a required tail. Inspect thresholds.tsv.");
        if (fit.nonfiniteBounds()>0) warnings.add(fit.nonfiniteBounds()+" intervals have nonfinite bounds. Check missing predictions, calibration residuals, group sizes and alpha before interpretation.");
        if (fit.missingGroups()>0) warnings.add(fit.missingGroups()+" entries had no group. Upstream leaves both endpoints at zero. Exclude these entries or supply complete grouping.");
        if (FollowupSupport.bool(o,"long",false)) {
            var present=new HashSet<>(SpageMatrix.header(observedPath));
            var measured=genes.stream().filter(present::contains).toList();
            var data=TissueTables.align(observedPath,cells,measured);var lookup=TissueTables.index(measured);
            try (var out=VariantScoreAnalysis.output(dir,"intervals.tsv","cell","gene","alpha","observed","predicted","uncertainty","lower","upper")) {
                for (int i=0;i<cells.size();i++) for (int j=0;j<genes.size();j++) {
                    String gene=genes.get(j);var column=lookup.get(gene);
                    out.printRecord(cells.get(i),gene,alpha,column==null?"NA":TissueTables.value(data[i][column]),
                            TissueTables.value(g[i][j]),TissueTables.value(scale[i][j]),TissueTables.value(fit.lower()[i][j]),TissueTables.value(fit.upper()[i][j]));
                }
            }
        }
        manifest.put("release",release);manifest.put("alpha",alpha);manifest.put("symmetric",symmetric);
        manifest.put("weight",weight);manifest.put("weight_n_pc",weightPcs);manifest.put("add_one",addOne);
        manifest.put("mean_normalized",norm);manifest.put("cells",cells.size());manifest.put("predicted_genes",genes.size());
        manifest.put("calibration_genes",names.size());manifest.put("nonfinite_bounds",fit.nonfiniteBounds());
    }
}
