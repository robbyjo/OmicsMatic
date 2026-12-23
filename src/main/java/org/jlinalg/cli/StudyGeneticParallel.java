/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.GeneticParallel;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class StudyGeneticParallel {
    private StudyGeneticParallel() {}
    private record Matrix(List<String> keys, double[][] data) {}

    private static Matrix read(Path file, String id, List<String> expected) throws IOException {
        try (var table = open(file,id)) {
            var header = table.getHeaderNames();
            var keys = header.subList(1,header.size());
            int n = keys.size();
            if (!header.get(0).equals(id)) throw new IOException("First column must be " + id);
            if (expected != null && !keys.equals(expected))
                throw new IOException("Check V_Stand labels. Use row:column in lower triangle column order including the diagonal");
            if (expected == null && (n < 3 || n > 24 || keys.stream().anyMatch(k ->
                    k.isBlank() || !k.equals(k.strip()) || k.matches("(?s).*[:\"\\t\\r\\n].*"))))
                throw new IOException("Supply 3 to 24 distinct trait names without padding, colons, tabs, quotes or line breaks");
            int i = 0;
            double[][] x = new double[n][n];
            for (var row : table) {
                if (i == n || !field(row,id).equals(keys.get(i)))
                    throw new IOException("Match each " + id + " row to its column in order");
                for (int j = 0; j < n; j++) x[i][j] = number(field(row,keys.get(j)),keys.get(j));
                if (expected == null && Math.abs(x[i][i] - 1) > 1e-12)
                    throw new IOException("Use standardized S_Stand with unit diagonal. Check " + keys.get(i));
                i++;
            }
            if (i != n) throw new IOException("Supply all " + n + " rows for " + id);
            return new Matrix(List.copyOf(keys),GeneticParallel.symmetric(x));
        }
    }

    static void run(Path input, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String method = FollowupSupport.required(opts,"method");
        boolean fa = method.equals("fa");
        if (!fa && !method.equals("pca")) throw new IOException("Use --method pca or fa");
        if (!fa && (opts.containsKey("rscript") || opts.containsKey("timeout")))
            throw new IOException("Only --method fa accepts --rscript and --timeout");
        String mode = opts.getOrDefault("covariance","full");
        boolean diagonal = mode.equals("diagonal");
        if (!diagonal && !mode.equals("full")) throw new IOException("Use --covariance full or diagonal");
        int reps = positive(opts.getOrDefault("replicates","1000"),"replicates");
        int seed = positive(opts.getOrDefault("seed","150519"),"seed");
        double p = number(opts.getOrDefault("percentile","0.95"),"percentile");
        if (reps < 2 || reps > 100000 || !(p > 0 && p < 1))
            throw new IOException("Use 2 to 100000 replicates and 0 < --percentile < 1");
        boolean audit = PhmTables.flag(opts,"audit",false);
        Pin sampling = input(opts,"sampling");
        var s = read(input,"trait",null);
        int n = s.keys.size(), m = n * (n + 1) / 2;
        if ((long)reps * m * m > 300000000L)
            throw new IOException("Reduce replicates. Limit is 300 million packed covariance operations per run");
        var keys = new ArrayList<String>();
        double[][] packed = new double[reps + 1][];
        packed[0] = new double[m];
        for (int col = 0; col < n; col++) for (int row = col; row < n; row++) {
            packed[0][keys.size()] = s.data[row][col];
            keys.add(s.keys.get(row) + ":" + s.keys.get(col));
        }
        var v = read(sampling.path(),"pair",keys);
        var engine = new GeneticParallel(n,v.data);
        Path r = fa ? StudyParallelFactors.runtime(opts) : null;
        manifest.put("sampling_sha256",sampling.sha256());
        manifest.put("traits",s.keys);
        manifest.put("packed_order",keys);
        manifest.put("seed",seed);
        manifest.put("replicates",reps);
        manifest.put("percentile",p);
        manifest.put("covariance",mode);
        manifest.put("method",method);
        manifest.put("minimum_sampling_eigenvalue",engine.minimumEigenvalue());
        manifest.put("clipped_sampling_eigenvalues",engine.clippedEigenvalues());
        boolean zero = true;
        for (int i = 0; i < m; i++) if (v.data[i][i] > 0) zero = false;
        if (zero) warnings.add("Zero sampling variance. All null matrices are identical. Verify V_Stand.");
        if (!diagonal && engine.clippedEigenvalues() > 0)
            warnings.add("Small negative V_Stand eigenvalues clipped to zero. Check precision and the manifest.");
        if (diagonal) warnings.add("Diagonal sensitivity run. Sampling covariances were ignored. Compare with full mode.");
        if (reps * Math.min(p,1-p) < 10) warnings.add("Few simulations in the selected tail. Increase --replicates.");
        if (engine.principalValues(packed[0])[n-1] <= 0)
            warnings.add("Observed S_Stand is not positive definite. Check rounding, scaling and redundant traits.");
        var rng = new Random(seed);
        double[] z = new double[m];
        try (var normal = audit ? output(dir,"normals.tsv",keys.toArray(String[]::new)) : null) {
            for (int i = 1; i <= reps; i++) {
                for (int j = 0; j < m; j++) z[j] = rng.nextGaussian();
                packed[i] = engine.sample(z,diagonal);
                if (normal != null) normal.printRecord(Arrays.stream(z).boxed().toArray());
            }
        }
        double[][] values = fa ? StudyParallelFactors.fit(r,positive(opts.getOrDefault("timeout","3600"),"timeout"),
                dir,n,packed,audit,manifest,warnings) : Arrays.stream(packed).map(engine::principalValues).toArray(double[][]::new);
        sampling.check();
        report(dir,method,mode,values,p,seed,warnings);
    }

    private static void report(Path dir, String method, String mode, double[][] values, double p,
                               int seed, List<String> warnings) throws IOException {
        double[] observed = values[0];
        int reps = values.length - 1;
        var comparison = GeneticParallel.compare(observed,Arrays.copyOfRange(values,1,values.length),p);
        Integer first = comparison.beforeFirstBelow();
        if (first == null)
            warnings.add("No observed rank fell below its cutoff. Do not interpret the script fallback as an estimated count.");
        if (comparison.ties() > 0 || comparison.recrossed())
            warnings.add("Ties or repeated crossings. Check eigenvalues.tsv and compare both retention rules.");
        try (var table = output(dir,"summary.tsv","method","covariance","replicates","percentile","seed",
                "before_first_below","last_above","script_count","ties","recrossed")) {
            String fallback = method.equals("fa") ? "1" : "Inf";
            table.printRecord(method,mode,reps,p,seed,first == null ? "NA" : first,comparison.lastAbove(),
                    first == null ? fallback : first,comparison.ties(),comparison.recrossed());
        }
        try (var out = output(dir,"eigenvalues.tsv","rank","observed","cutoff","difference","above")) {
            for (int j = 0; j < observed.length; j++) {
                double q = comparison.thresholds().get(j);
                out.printRecord(j+1,observed[j],q,observed[j]-q,observed[j]>q);
            }
        }
        String[] names = new String[observed.length+1];
        names[0] = "draw";
        for (int i = 1; i < names.length; i++) names[i] = "rank_" + i;
        try (var out = output(dir,"simulated.tsv",names)) {
            for (int i = 1; i <= reps; i++) {
                Object[] row = new Object[names.length];
                row[0] = i;
                for (int j = 0; j < values[i].length; j++) row[j+1] = values[i][j];
                out.printRecord(row);
            }
        }
    }
}
