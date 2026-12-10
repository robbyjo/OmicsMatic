/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.math3.linear.*;

/** Closed-form quantitative update in framework/est_maxlikelihood.py from LTPI v1.0. */
final class LtpiNativeQuantitative {
    private record Configuration(double mean, double spread) {}
    private record Result(String iid, String configuration, double raw) {}
    private LtpiNativeQuantitative() {}

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path phenotypeFile = Path.of(FollowupSupport.required(options,"con"));
        String prefix = FollowupSupport.required(options,"bout");
        var phenotypes = LtpiNativeData.read(phenotypeFile,false);
        int iid = phenotypes.column("IID");
        var auxiliary = new ArrayList<>(phenotypes.header());
        auxiliary.remove(iid);
        if (auxiliary.isEmpty()) throw new IOException("Supply at least one quantitative auxiliary trait");
        var genetic = LtpiNativeData.covariance(Path.of(FollowupSupport.required(options,"gencov")));
        String target = genetic.names().get(0);
        if (auxiliary.contains(target)) throw new IOException("The target trait " + target + " is also a quantitative input");
        var traits = new ArrayList<>(List.of(target));
        traits.addAll(auxiliary);
        double[][] inputG = genetic.subset(traits).matrix();
        double[][] inputE = new double[traits.size()][traits.size()];
        if (options.containsKey("envcov")) {
            inputE = LtpiNativeData.covariance(Path.of(options.get("envcov"))).subset(traits).matrix();
        } else {
            for (int i = 0; i < traits.size(); i++) inputE[i][i] = 1 - inputG[i][i];
            warnings.add("Using the source default environmental covariance with diagonal 1 − diag(G) and zero off-diagonals.");
        }
        double[][] g = LtpiNativeData.prepare(inputG,"genetic",warnings);
        double[][] e = LtpiNativeData.prepare(inputE,"environmental",warnings);
        if (!(g[0][0] > 0)) throw new IOException("Target genetic variance must be positive");
        var configurations = configurations(Path.of(prefix + ".config_summary"), warnings);
        var membership = membership(Path.of(prefix + ".ltpi_scores.gz"));
        int[] columns = new int[auxiliary.size()];
        for (int i = 0; i < columns.length; i++) columns[i] = phenotypes.column(auxiliary.get(i));
        // Keep repeated observed-trait patterns cheap without holding one fitted matrix per sample.
        var patterns = new LinkedHashMap<BitSet,double[]>(32,0.75f,true) {
            @Override protected boolean removeEldestEntry(Map.Entry<BitSet,double[]> first) { return size() > 256; }
        };
        var results = new ArrayList<Result>();
        var seen = new HashSet<String>();
        int dropped = 0, unreportable = 0;
        for (String[] row : phenotypes.rows()) {
            String id = LtpiNativeData.id(row[iid],"IID");
            if (!seen.add(id)) throw new IOException("Duplicate quantitative IID " + id);
            double[] q = new double[columns.length];
            BitSet observed = new BitSet(q.length);
            for (int i = 0; i < q.length; i++) {
                q[i] = LtpiNativeData.numeric(row[columns[i]],true,auxiliary.get(i));
                if (!Double.isNaN(q[i])) observed.set(i);
            }
            if (observed.isEmpty()) { dropped++; continue; }
            String key = membership.get(id);
            if (key == null) throw new IOException("IID missing from binary scores: " + id);
            Configuration conf = configurations.get(key);
            if (conf == null) throw new IOException("Configuration missing from binary summary: " + key);
            double[] beta = patterns.get(observed);
            if (beta == null) {
                beta = weights(g,e,observed);
                patterns.put(observed, beta);
            }
            double contribution = 0;
            int j = 0;
            for (int i = observed.nextSetBit(0); i >= 0; i = observed.nextSetBit(i+1)) contribution += beta[j++]*q[i];
            double score = conf.mean + conf.spread / Math.sqrt(g[0][0]) * contribution;
            if (Double.isInfinite(score)) throw new IOException("Liability calculation overflow for IID " + id);
            if (Double.isNaN(score)) unreportable++;
            results.add(new Result(id,key,score));
        }
        if (dropped != 0) warnings.add("Omitted " + dropped + " rows with all quantitative traits missing, as in LTPI.");
        if (unreportable != 0) warnings.add("Retained NA liability for " + unreportable + " rows with unavailable binary configuration estimates.");
        boolean rint = Boolean.parseBoolean(options.getOrDefault("rint","false"));
        double[] ranks = rint ? rank(resultValues(results)) : null;
        String[] header = rint ? new String[]{"IID","LTPI","CONF","obs_LTPI"} : new String[]{"IID","LTPI","CONF"};
        try (var table = VariantScoreAnalysis.output(out,"ltpi_scores.tsv",header)) {
            for (int i = 0; i < results.size(); i++) {
                Result r = results.get(i);
                String raw = LtpiNativeData.formatted(r.raw);
                if (rint) table.printRecord(r.iid,LtpiNativeData.formatted(ranks[i]),r.configuration,raw);
                else table.printRecord(r.iid,raw,r.configuration);
            }
        }
        manifest.put("target",target);
        manifest.put("quantitative_traits",auxiliary);
        manifest.put("input_rows",phenotypes.rows().size());
        manifest.put("all_quantitative_missing",dropped);
        manifest.put("reported_rows",results.size());
        manifest.put("rint",rint);
        manifest.put("binary_estimates", "EG and G_SE joined by IID and CONF; no binary Monte Carlo rerun");
    }

    private static Map<String,Configuration> configurations(Path path,List<String> warnings) throws IOException {
        var t = LtpiNativeData.read(path,false);
        int conf = t.column("CONF"), eg = t.column("EG"), se = t.column("G_SE");
        var result = new LinkedHashMap<String,Configuration>();
        int present = 0;
        double total = 0;
        for (String[] row : t.rows()) {
            String key = LtpiNativeData.id(row[conf],"CONF");
            double mean = LtpiNativeData.numeric(row[eg],true,"EG");
            double spread = LtpiNativeData.numeric(row[se],true,"G_SE");
            if (spread < 0) throw new IOException("G_SE must be nonnegative for " + key);
            if (!Double.isNaN(spread)) { total += spread; present++; }
            if (result.putIfAbsent(key,new Configuration(mean,spread)) != null) throw new IOException("Duplicate CONF " + key);
        }
        if (present > 0 && present < result.size()) {
            double average = total / present;
            result.replaceAll((key,c) -> Double.isNaN(c.spread) ? new Configuration(c.mean,average) : c);
            warnings.add("Filled " + (result.size()-present) + " missing G_SE values with the unweighted mean across configurations.");
        }
        return result;
    }

    private static Map<String,String> membership(Path path) throws IOException {
        var t = LtpiNativeData.read(path,true);
        int id = t.column("IID"), key = t.column("CONF");
        t.column("LTPI");
        var result = new HashMap<String,String>();
        for (String[] row : t.rows()) {
            String iid = LtpiNativeData.id(row[id],"IID");
            if (result.putIfAbsent(iid,LtpiNativeData.id(row[key],"CONF")) != null) throw new IOException("Duplicate binary IID " + iid);
        }
        return result;
    }

    private static double[] weights(double[][] g,double[][] e,BitSet observed) throws IOException {
        int[] index = observed.stream().map(i -> i+1).toArray();
        int n = index.length;
        double[][] block = new double[n][n];
        double[] cross = new double[n];
        for (int i = 0; i < n; i++) {
            cross[i] = g[index[i]][0];
            for (int j = 0; j < n; j++) block[i][j] = g[index[i]][index[j]] + e[index[i]][index[j]];
        }
        var solver = new LUDecomposition(new Array2DRowRealMatrix(block,false),Double.MIN_NORMAL).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Singular covariance among the observed quantitative traits " + observed);
        return solver.solve(new ArrayRealVector(cross,false)).toArray();
    }

    private static double[] resultValues(List<Result> rows) {
        return rows.stream().mapToDouble(Result::raw).toArray();
    }

    static double[] rank(double[] x) {
        Integer[] order = new Integer[x.length];
        for (int i = 0; i < x.length; i++) order[i] = i;
        Arrays.sort(order, Comparator.comparingDouble(i -> x[i] == 0 ? 0 : x[i]));
        double[] result = new double[x.length];
        Arrays.fill(result,Double.NaN);
        for (int first = 0; first < order.length && !Double.isNaN(x[order[first]]);) {
            int end = first+1;
            while (end < order.length && x[order[end]] == x[order[first]]) end++;
            double meanRank = (first + 1.0 + end)/2;
            double z = Normal.quantile((meanRank - 0.375)/(x.length + 0.25),0,1,true,false);
            for (int i = first; i < end; i++) result[order[i]] = z;
            first = end;
        }
        return result;
    }
}
