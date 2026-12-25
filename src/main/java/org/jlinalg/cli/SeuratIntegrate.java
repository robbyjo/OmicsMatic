/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratTransfer.Matrix;
import org.jlinalg.singlecell.*;
import org.jlinalg.singlecell.SeuratTransferWeights.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-object expression integration with explicit, replayable weight coordinates. */
final class SeuratIntegrate {
    private SeuratIntegrate() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args,Set.of("reference","query","features","dims","k-anchor","k-score",
                "l2","weight-space","anchors","neighbors","k-weight","sd-weight","out"));
        return VariantScoreAnalysis.execute("seurat-groups","integrate",opts,out,err,
                (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean replay = opts.containsKey("anchors");
        if (replay) {
            if (!opts.containsKey("weight-space"))
                throw new IOException("Supply --weight-space with --anchors");
            for (String key : List.of("k-anchor","k-score","features","dims","l2"))
                if (opts.containsKey(key)) throw new IOException("Remove --"+key+" when using --anchors");
        }
        var pins = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : List.of("reference","query","features","anchors","weight-space","neighbors")) {
            if (!opts.containsKey(key) && !key.equals("reference") && !key.equals("query")) continue;
            Pin p = input(opts,key);
            for (Pin prev : pins.values()) if (Files.isSameFile(prev.path(),p.path()))
                throw new IOException("Supply a separate file for --"+key);
            pins.put(key,p);
            hashes.put(key,p.sha256());
        }
        meta.put("input_sha256",hashes);
        Matrix ref = SeuratTransfer.matrix(pins.get("reference"));
        Matrix q = SeuratTransfer.matrix(pins.get("query"));
        if (!ref.header().equals(q.header()))
            throw new IOException("Match ordered gene columns in --reference and --query");
        if (!Collections.disjoint(new HashSet<>(ref.ids()),q.ids()))
            throw new IOException("Use distinct cell IDs across both matrices. Prefix them by dataset if necessary");
        int n = q.ids().size();
        int k = FollowupSupport.integer(opts,"k-weight",100,2,n);
        double sd = FollowupSupport.number(opts,"sd-weight",1);
        if ((long)n*k>Integer.MAX_VALUE-8L) throw new IOException("Neighbor count exceeds array capacity");
        Matrix space = null;
        if (pins.containsKey("weight-space")) {
            space = SeuratTransfer.matrix(pins.get("weight-space"));
            if (!space.ids().equals(q.ids())) throw new IOException("Match --weight-space cells to --query in order");
        }
        Anchor[] anchors;
        if (replay) {
            anchors = SeuratTransfer.readAnchors(pins.get("anchors"),ref.ids(),q.ids());
        } else {
            int max = Math.min(ref.ids().size(),n)-1;
            int d = FollowupSupport.integer(opts,"dims",30,1,max);
            int ka = FollowupSupport.integer(opts,"k-anchor",5,1,max);
            int ks = FollowupSupport.integer(opts,"k-score",30,1,max);
            boolean l2 = FollowupSupport.bool(opts,"l2",true);
            int[] features = selected(pins.get("features"),q.header());
            var discovery = SeuratIntegration.discover(ref.data(),q.data(),features,d,ka,ks,l2);
            anchors = discovery.anchors();
            if (space==null) {
                var names = new ArrayList<String>();
                names.add("cell");
                for (int c=1;c<=d;c++) names.add("PC_"+c);
                space = new Matrix(q.ids(),names,discovery.queryScores());
            }
            meta.put("dims",d);
            meta.put("k_anchor",ka);
            meta.put("k_score",ks);
            meta.put("l2_for_discovery",l2);
            meta.put("pca_features",discovery.features().length);
            int skipped = features.length-discovery.features().length;
            if (skipped>0) warnings.add("Excluded "+skipped+" constant features from PCA. Check features.tsv."
                    +" All expression columns remain in the correction.");
            try (var use = output(dir,"features.tsv","feature","rank")) {
                int rank = 0;
                for (int j : discovery.features()) use.printRecord(q.header().get(j+1),++rank);
            }
            warnings.add("Check features.tsv and the selected dimensions. Exact PCA and exhaustive ranks can differ"
                    +" from truncated PCA, ties or approximate searches. Supply --anchors and --weight-space to replay.");
        }
        boolean ranks = pins.containsKey("neighbors");
        Neighbor[][] ranked = ranks ? SeuratTransfer.readRanks(pins.get("neighbors"),space,k)
                : SeuratAnchors.neighbors(space.data(),anchors,k);
        var result = SeuratIntegration.integrate(ref.data(),q.data(),anchors,ranked,sd);
        for (Pin pin : pins.values()) pin.check();
        meta.put("profile","Seurat 5.6.0 pairwise LogNormalize IntegrateData");
        meta.put("anchor_source",replay ? "supplied" : "reciprocal-pca");
        meta.put("weight_space",pins.containsKey("weight-space") ? "supplied" : "query-pca");
        meta.put("weight_dimensions",space.header().size()-1);
        meta.put("weight_search",ranks ? "supplied" : "exhaustive-float");
        meta.put("reference_cells",ref.ids().size());
        meta.put("query_cells",n);
        meta.put("genes",q.header().size()-1);
        meta.put("anchor_pairs",anchors.length);
        meta.put("anchored_query_cells",Arrays.stream(anchors).mapToInt(Anchor::query).distinct().count());
        meta.put("k_weight",k);
        meta.put("sd_weight",sd);
        meta.put("positive_weights",result.weights().rows().length);
        warnings.add(ranks ? "Verify the supplied weight coordinates, neighbor ranks and search settings."
                : "Weights use exhaustive Euclidean search. Supply --neighbors to preserve original Annoy ranks.");
        warnings.add("Verify both inputs are LogNormalize expression. Reference rows are unchanged."
                +" Corrected query values can be negative. Use original counts for count models.");
        write(dir,ref,q,space,anchors,ranked,result);
    }

    private static int[] selected(Pin pin, List<String> header) throws IOException {
        if (pin==null) return java.util.stream.IntStream.range(0,header.size()-1).toArray();
        var index = new HashMap<String,Integer>();
        for (int i=1;i<header.size();i++) index.put(header.get(i),i-1);
        var result = new ArrayList<Integer>();
        try (var table = open(pin.path(),CSVFormat.TDF,"feature")) {
            boolean ranked = table.getHeaderNames().equals(List.of("feature","rank"));
            if (!ranked && !table.getHeaderNames().equals(List.of("feature")))
                throw new IOException("Supply feature, optionally followed by rank");
            for (var row : table) {
                String name = field(row,"feature");
                Integer j = index.remove(name);
                if (j==null) throw new IOException("Unknown or repeated feature "+name);
                if (ranked && positive(field(row,"rank"),"rank")!=result.size()+1)
                    throw new IOException("Use consecutive one-based ranks in feature order");
                result.add(j);
            }
        }
        return result.stream().mapToInt(i->i).toArray();
    }

    private static void write(Path dir, Matrix ref, Matrix q, Matrix space, Anchor[] anchors,
                              Neighbor[][] ranked, SeuratIntegration.Result result) throws IOException {
        String[] genes = ref.header().toArray(String[]::new);
        Weights w = result.weights();
        try (var pairs = output(dir,"anchors.tsv","reference_cell","query_cell","score");
             var ranks = output(dir,"neighbors.tsv","cell","rank","anchor_query","distance");
             var sparse = output(dir,"weights.tsv","cell","anchor","weight");
             var pcs = output(dir,"weight-space.tsv",space.header().toArray(String[]::new));
             var delta = output(dir,"corrections.tsv",genes);
             var integrated = output(dir,"integrated.tsv",genes)) {
            for (Anchor a : anchors)
                pairs.printRecord(ref.ids().get(a.reference()),q.ids().get(a.query()),a.score());
            for (int i=0;i<ref.ids().size();i++) integrated.printRecord(row(ref.ids().get(i),ref.data()[i]));
            for (int i=0;i<q.ids().size();i++) {
                String cell = q.ids().get(i);
                pcs.printRecord(row(cell,space.data()[i]));
                delta.printRecord(row(cell,result.corrections()[i]));
                integrated.printRecord(row(cell,result.corrected()[i]));
                for (int j=0;j<ranked[i].length;j++) {
                    Neighbor hit = ranked[i][j];
                    ranks.printRecord(cell,j+1,q.ids().get(hit.query()),hit.distance());
                }
                for (int p=w.pointers()[i];p<w.pointers()[i+1];p++)
                    sparse.printRecord(cell,w.rows()[p]+1,w.weights()[p]);
            }
        }
    }

    private static Object[] row(String cell, double[] data) {
        Object[] fields = new Object[data.length+1];
        fields[0] = cell;
        for (int j=0;j<data.length;j++) fields[j+1] = data[j];
        return fields;
    }
}
