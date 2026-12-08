/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;

/** The SpaGE branch of TISSUE predict_gene_expression, including joint held-out folds. */
final class TissueCrossFit {
    private TissueCrossFit() {}
    static final String HELP="""
        tissue predict-spage --reference RNA.tsv --spatial SPATIAL.tsv --targets LIST --n-pv N --out NEW
          Predict targets on the full shared panel, shuffle calibration genes and refit SpaGE per held-out fold.
          Optional --calibration-genes LIST --folds N (default leave-one-gene-out) --seed 444.
          --initial-seed 444 or --initial-rng-state FILE controls PCA before the upstream shuffle reseeds NumPy.
          Inputs are normalized expression. Use predictions.tsv, observed.tsv and calibration.txt with tissue intervals.
        """;

    private static Map<String,String> originalNames(Path file) throws IOException {
        var labels=new LinkedHashMap<String,String>();
        for (String g:SpageMatrix.header(file)) labels.putIfAbsent(g.toLowerCase(Locale.ROOT),g);
        return labels;
    }

    static void run(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        Path ref=SpageCli.input(o,"reference",m),sp=SpageCli.input(o,"spatial",m);
        var refNames=originalNames(ref);var spNames=originalNames(sp);
        if (refNames.size()!=SpageMatrix.header(ref).size() || spNames.size()!=SpageMatrix.header(sp).size())
            warnings.add("After lowercase conversion, the first matching column was retained for each duplicate gene, as in TISSUE.");
        var targets=SpageCli.genes(SpageCli.input(o,"targets",m)).stream().map(s->s.toLowerCase(Locale.ROOT)).toList();
        if (new HashSet<>(targets).size()!=targets.size()) throw new IOException("Targets are duplicated after lowercase conversion");
        if (!refNames.keySet().containsAll(targets)) throw new IOException("A target gene is absent from the RNA reference");
        if (targets.stream().anyMatch(spNames::containsKey)) warnings.add("A target is already measured in the spatial panel. Upstream includes it in the full-panel target fit.");
        var selected=o.containsKey("calibration-genes")?SpageCli.genes(SpageCli.input(o,"calibration-genes",m)):List.copyOf(spNames.keySet());
        var calibration=new ArrayList<String>();var used=new HashSet<String>();
        for (String name:selected) {
            String g=name.toLowerCase(Locale.ROOT);
            if (!refNames.containsKey(g) || targets.contains(g)) continue;
            if (!spNames.containsKey(g) || !used.add(g)) throw new IOException("Missing or duplicate spatial calibration gene "+g);
            calibration.add(g);
        }
        if (selected.size()!=calibration.size()) warnings.add((selected.size()-calibration.size())+" calibration names overlapped targets or lacked RNA measurements and were omitted.");
        if (calibration.isEmpty()) throw new IOException("No suitable calibration genes");
        var shared=refNames.keySet().stream().filter(spNames::containsKey).sorted().toList();
        var refGenes=new LinkedHashSet<>(shared);refGenes.addAll(targets);
        var r=SpageMatrix.read(ref,refGenes.stream().map(refNames::get).toList());
        var q=SpageMatrix.read(sp,shared.stream().map(spNames::get).toList());
        if (r.cells().size()<SpageModel.NEIGHBORS) throw new IOException("SpaGE requires at least 50 reference cells");
        int factors=FollowupSupport.integer(o,"n-pv",15,1,Integer.MAX_VALUE);
        int folds=FollowupSupport.integer(o,"folds",calibration.size(),1,Integer.MAX_VALUE);
        if (folds>calibration.size()) {warnings.add("Fold count reduced to the number of calibration genes.");folds=calibration.size();}
        if (o.containsKey("initial-seed") && o.containsKey("initial-rng-state")) throw new IOException("Supply one initial random-state option");
        var initial=o.containsKey("initial-rng-state")?SpageRandomState.read(SpageCli.input(o,"initial-rng-state",m)):
                new SpageRandomState(Long.parseLong(o.getOrDefault("initial-seed","444")));
        var refIndex=TissueTables.index(List.copyOf(refGenes));var markers=TissueTables.index(shared);
        double[][] predictions=new double[q.cells().size()][targets.size()+calibration.size()];
        var panel=IntStream.range(0,shared.size()).toArray();
        var first=fit(r,q,panel,factors,initial,targets.stream().mapToInt(refIndex::get).toArray(),predictions,0);
        var stats=new long[]{first[0],first[1],first[2]};
        long seed=Long.parseLong(o.getOrDefault("seed","444"));
        var rng=new SpageRandomState(seed);
        for (int i=calibration.size()-1;i>0;i--) Collections.swap(calibration,i,rng.below(i+1));
        int start=0;
        try (var out=VariantScoreAnalysis.output(dir,"folds.tsv","gene","fold")) {
            for (int f=0;f<folds;f++) {
                int len=calibration.size()/folds+(f<calibration.size()%folds?1:0);
                var held=calibration.subList(start,start+len);
                var mask=new HashSet<>(held);
                int[] training=IntStream.range(0,shared.size()).filter(j->!mask.contains(shared.get(j))).toArray();
                long[] diag=fit(r,q,training,factors,rng,held.stream().mapToInt(refIndex::get).toArray(),predictions,targets.size()+start);
                for (int j=0;j<stats.length;j++) stats[j]+=diag[j];
                for (String g:held) out.printRecord(g,f+1);
                start+=len;
            }
        }
        var genes=new ArrayList<>(targets);genes.addAll(calibration);
        TissueTables.write(dir,"predictions.tsv",q.cells(),genes,predictions);
        var observedNames=genes.stream().filter(markers::containsKey).toList();
        double[][] obs=new double[q.cells().size()][observedNames.size()];
        for (int j=0;j<observedNames.size();j++) {
            int col=markers.get(observedNames.get(j));
            for (int i=0;i<obs.length;i++) obs[i][j]=q.values()[i][col];
        }
        TissueTables.write(dir,"observed.tsv",q.cells(),observedNames,obs);
        java.nio.file.Files.write(dir.resolve("calibration.txt"),calibration);
        if (stats[0]>0) warnings.add(stats[0]+" cell-fits had tied membership at the 50th neighbor. Check the original ordered input and prediction when ties matter.");
        if (stats[1]>0 || stats[2]>0) warnings.add(stats[1]+" cell-fits had no eligible neighbors (upstream zero) and "+stats[2]+" had undefined weights. Inspect the reference before using these predictions for calibration.");
        m.put("reference_cells",r.cells().size());m.put("spatial_cells",q.cells().size());m.put("shared_genes",shared.size());
        m.put("n_pv",factors);m.put("folds",folds);m.put("shuffle_seed",seed);m.put("calibration_genes",calibration.size());
        m.put("boundary_ties",stats[0]);m.put("empty_neighborhoods",stats[1]);m.put("undefined_weights",stats[2]);
    }

    private static long[] fit(SpageMatrix r,SpageMatrix q,int[] shared,int pv,SpageRandomState rng,
                              int[] targets,double[][] output,int offset) throws IOException {
        if (pv>Math.min(shared.length,Math.min(q.cells().size(),r.cells().size())))
            throw new IOException("--n-pv exceeds the cells or shared training genes in a fold. Reduce --n-pv or revise the held-out panels");
        var model=SpageModel.fit(r.standardized(shared),q.standardized(shared),pv,false,rng);
        long[] counts=new long[3];
        for (int i=0;i<q.cells().size();i++) {
            var row=SpageModel.transfer(model.reference(),model.spatial()[i],r.values(),targets);
            System.arraycopy(row.predictions(),0,output[i],offset,targets.length);
            if (row.tiedBoundary()) counts[0]++;
            if (row.eligible()==0) counts[1]++;
            if (row.undefinedWeights()) counts[2]++;
        }
        return counts;
    }
}
