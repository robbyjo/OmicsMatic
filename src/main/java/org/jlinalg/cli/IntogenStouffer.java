/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.multipletesting.WeightedBenjaminiHochberg;

/** The v2023 weighted Stouffer columns before and after the source's OncodriveFML partial correction. */
final class IntogenStouffer {
    private IntogenStouffer() {}
    private record Score(String gene, double p) {}
    private record Fml(String q, String samples, String muts, String recurrence) {}
    private record Joined(int index, Fml fml) {}

    static double combine(double[] p, double[] weights) {
        double weightedZ = 0, squaredWeights = 0;
        for (int i = 0; i < p.length; i++) {
            // Source trim_nans discards NaN and anything >= 1, then truncate floors at 1e-16.
            if (!(p[i] < 1)) continue;
            double weight = Math.abs(weights[i]);
            double z = Normal.quantile(Math.max(1e-16,p[i]), 0, 1, false, false);
            weightedZ += weight * z;
            squaredWeights += weight * weight;
        }
        return Normal.cumulative(weightedZ / Math.sqrt(squaredWeights),0,1,false,false);
    }

    private static double[] adjust(List<Double> values) {
        if (values.isEmpty()) return new double[0];
        return WeightedBenjaminiHochberg.adjust(values.stream().mapToDouble(Double::doubleValue).toArray());
    }

    static Map<String,Object> run(Map<String,String> options, Path out) throws IOException {
        var columns = IntogenTables.METHODS.stream().map(x -> "PVALUE_"+x).toList();
        var required = new ArrayList<>(columns);
        required.add("SYMBOL");
        var weights = IntogenTables.weights(IntogenCli.file(options,"weights"));
        var scores = new ArrayList<Score>();
        var seen = new HashSet<String>();
        var warnings = new ArrayList<String>();
        try (var input = IntogenTables.open(IntogenCli.file(options,"pvalues"),required);
             var omitted = Files.newBufferedWriter(out.resolve("excluded.tsv"))) {
            omitted.write("SYMBOL\treason\n");
            for (var row : input) {
                String gene = row.get("SYMBOL");
                if (gene.isBlank() || !seen.add(gene))
                    throw new IOException("Expected one nonempty SYMBOL per original step1b row: "+gene);
                double[] p = new double[columns.size()];
                for (int i=0;i<p.length;i++) p[i] = IntogenTables.numeric(row.get(columns.get(i)));
                double combined = combine(p,weights);
                if (Double.isFinite(combined)) scores.add(new Score(gene,combined));
                else FollowupSupport.row(omitted,new String[]{gene,"nonfinite weighted Stouffer P"});
            }
        }
        if (scores.isEmpty()) throw new IOException("No finite weighted Stouffer P values. Check usable methods and optimized weights");
        if (scores.size()!=seen.size()) warnings.add((seen.size()-scores.size())+" genes have no finite weighted Stouffer P and were excluded before BH, as in v2023. See excluded.tsv.");

        boolean withCgc = options.containsKey("cgc");
        Set<String> cgc = withCgc ? IntogenTables.symbols(IntogenCli.file(options,"cgc")) : Set.of();
        var pCgc = new ArrayList<Double>();
        for (var score : scores) if (cgc.contains(score.gene)) pCgc.add(score.p);
        if (withCgc && pCgc.isEmpty()) throw new IOException("The supplied CGC and the genes with finite combined P have no overlap; the original CGC BH family is empty");
        if (!withCgc) warnings.add("CGC-specific BH was skipped. Supply --cgc with an authorized census table to compute this column.");
        double[] cgcQ = adjust(pCgc);
        double[] allQ = adjust(scores.stream().map(Score::p).toList());

        var evidence = new LinkedHashMap<String,List<Fml>>();
        boolean integerFml = true;
        var fmlCols = List.of("SYMBOL","Q_VALUE","SAMPLES","MUTS","MUTS_RECURRENCE");
        try (var table = IntogenTables.open(IntogenCli.file(options,"fml"),fmlCols)) {
            for (var row : table) {
                String q=row.get("Q_VALUE");
                if (!q.strip().matches("[+-]?[0-9]+")) integerFml=false;
                evidence.computeIfAbsent(row.get("SYMBOL"),k -> new ArrayList<>())
                        .add(new Fml(q,row.get("SAMPLES"),row.get("MUTS"),row.get("MUTS_RECURRENCE")));
            }
        }
        var joined = new ArrayList<Joined>();
        var pFml = new ArrayList<Double>();
        var cgcByGene = new HashMap<String,Double>();
        int cgcIndex = 0;
        for (int i = 0; i < scores.size(); i++) {
            Score score = scores.get(i);
            if (!evidence.containsKey(score.gene)) integerFml=false; // A left-join NA promotes pandas integer columns to float.
            if (cgc.contains(score.gene)) cgcByGene.put(score.gene,cgcQ[cgcIndex++]);
            for (var row : evidence.getOrDefault(score.gene,List.of(new Fml("","","","")))) {
                joined.add(new Joined(i,row));
                if (!Double.isNaN(IntogenTables.numeric(row.q))) pFml.add(score.p);
            }
        }
        int fmlIndex = 0;
        double[] partial = adjust(pFml);
        if (integerFml && partial.length>0) {
            // v2023 assigns corrected values into the original Q_VALUE array. An int64 array truncates them.
            for (int i=0;i<partial.length;i++) partial[i]=(long)partial[i];
            warnings.add("The complete joined FML Q_VALUE column has integer dtype. The original pandas assignment truncates corrected Q values to integers; inspect QVALUE_before_fml and the source column formatting.");
        }
        if (partial.length == 0) warnings.add("No joined OncodriveFML Q_VALUE is populated. The final QVALUE_stouffer_w column is empty in the original partial correction.");
        try (var writer = Files.newBufferedWriter(out.resolve("stouffer.tsv"))) {
            writer.write("SYMBOL\tPVALUE_stouffer_w\tQVALUE_stouffer_w\tQVALUE_CGC_stouffer_w\tQVALUE_before_fml\tSAMPLES\tMUTS\tMUTS_RECURRENCE\n");
            for (var entry : joined) {
                Score score = scores.get(entry.index);
                Fml f = entry.fml;
                String finalQ = Double.isNaN(IntogenTables.numeric(f.q)) ? "" : IntogenTables.number(partial[fmlIndex++]);
                FollowupSupport.row(writer,new String[]{score.gene,IntogenTables.number(score.p), finalQ,
                        IntogenTables.number(cgcByGene.getOrDefault(score.gene,Double.NaN)),
                        IntogenTables.number(allQ[entry.index]),f.samples,f.muts,f.recurrence});
            }
        }
        return Map.of("input_genes",seen.size(),"finite_combined_genes",scores.size(),"output_rows",joined.size(),
                "cgc_family",pCgc.size(),"fml_family",pFml.size(),"method_order",IntogenTables.METHODS,"warnings",warnings);
    }
}
