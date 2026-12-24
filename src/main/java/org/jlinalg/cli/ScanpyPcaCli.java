/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Centered Scanpy PCA on the supplied expression layer. */
final class ScanpyPcaCli {
    private ScanpyPcaCli() {}

    static final String HELP = """
            scanpy-tools pca --matrix EXPR --cells CELLS.tsv --out NEW
              Native Java centered PCA. Prepare the intended expression layer before fitting.
              Dense TSV begins with gene and cell IDs. For gene-by-cell Matrix Market add --genes GENES.tsv.
              CELLS.tsv requires cell, GENES.tsv requires gene. Gzip is supported.
              [--mask SUBSET.tsv] supply gene IDs, or use --mask FEATURES.tsv --mask-column highly_variable
              for a keyed boolean flag on every gene. Omitting --mask uses all genes.
              [--components K] default min(50, min(cells, selected genes) - 1).
              [--solver auto|dense|sparse] [--dtype float32|float64] [--orientation feature|sample]
              [--variance-target FRACTION] [--exclude-pcs 1,3] select downstream PCs after the full fit.
              Read results/variance.tsv, gene-mask.tsv, scores.tsv, selected-scores.tsv and loadings.tsv.
              For original Python execution with H5AD use scanpy-tools --request REQUEST.json.
            """;
    private static final Set<String> KEYS = Set.of("matrix", "cells", "genes", "mask", "mask-column",
            "components", "solver", "dtype", "orientation", "variance-target", "exclude-pcs", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args, KEYS);
            return VariantScoreAnalysis.execute("scanpy-tools", "pca", o, out, err,
                    (dir, manifest, warnings) -> analyze(o, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scanpy-tools pca --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        for (String name : List.of("matrix","cells","genes","mask"))
            if (o.containsKey(name) || name.equals("matrix") || name.equals("cells"))
                pins.put(name, AnalysisFileSupport.input(o, name));
        String column = o.containsKey("mask-column") ? required(o,"mask-column") : null;
        if (column != null && (!pins.containsKey("mask") || column.equals("gene")))
            throw new IOException("Use --mask with a distinct boolean --mask-column");
        String dtype = o.getOrDefault("dtype","float32");
        String solver = o.getOrDefault("solver","auto");
        String orientation = o.getOrDefault("orientation","feature");
        if (!Set.of("float32","float64").contains(dtype)) throw new IOException("Select --dtype float32 or float64");
        if (!Set.of("auto","dense","sparse").contains(solver))
            throw new IOException("Select --solver auto, dense or sparse");
        if (!Set.of("feature","sample").contains(orientation))
            throw new IOException("Select --orientation feature or sample");
        var input = ScanpyPcaInput.read(pins.get("matrix").path(),
                pins.containsKey("genes") ? pins.get("genes").path() : null, pins.get("cells").path(),
                pins.containsKey("mask") ? pins.get("mask").path() : null, column);
        for (var e : pins.entrySet()) {
            var pin = e.getValue();
            pin.check();
            if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Input changed during PCA " + pin.path());
            manifest.put(e.getKey()+"_sha256",pin.sha256());
        }
        var a = input.assay();
        int n = a.cells.size(), p = a.features.size();
        int max = Math.min(n,p)-1;
        if (max < 1) throw new IOException("Provide at least two cells and two selected genes");
        if (!(a.totalVariance > 0) || !Double.isFinite(a.totalVariance))
            throw new IOException("No finite positive variance. Check the selected genes and expression scale");
        int k = integer(o,"components",Math.min(50,max),1,max);
        double target = o.containsKey("variance-target") ? finite(required(o,"variance-target"),"variance-target") : 0;
        if (o.containsKey("variance-target") && !(target > 0 && target <= 1))
            throw new IOException("Supply --variance-target in (0,1]");
        var exclude = new TreeSet<Integer>();
        if (o.containsKey("exclude-pcs")) {
            for (String value : required(o,"exclude-pcs").split(",",-1)) {
                if (!value.matches("[1-9][0-9]*") || Integer.parseInt(value) > k || !exclude.add(Integer.parseInt(value)))
                    throw new IOException("Specify unique one-based --exclude-pcs within 1 to " + k);
            }
        }
        // One additional axis reveals ties at the requested truncation boundary.
        int fitted = k+1;
        if (8.0*fitted*(p+6.0*fitted) > Runtime.getRuntime().maxMemory()*.50)
            throw new IOException("PCA basis exceeds available memory. Reduce --components or increase Java -Xmx");
        // Sparse trailing axes can be sensitive to a dominant first component.
        var fit = ScaterPca.fit(a,fitted,solver,1e-12);
        double[] fractions = new double[k], cumulative = new double[k];
        boolean tied = false;
        int keep = target == 0 ? k : 0;
        for (int j=0;j<k;j++) {
            double v = fit.variances()[j];
            if (!Double.isFinite(v) || v < 0) throw new IOException("Check PCA numerical scale");
            fractions[j] = v/a.totalVariance;
            cumulative[j] = fractions[j] + (j==0 ? 0 : cumulative[j-1]);
            if (keep==0 && cumulative[j] + 1e-12 >= target) keep = j+1;
            double tol = Math.max(1e-12, 2*fit.maxRelativeResidual())*fit.variances()[0];
            if (v <= tol || Math.abs(v - fit.variances()[j+1]) <= tol) tied = true;
        }
        if (!(cumulative[k-1] > 0 && cumulative[k-1] <= 1+1e-8))
            throw new IOException("Explained variance is inconsistent with the centered assay. Check expression scale");
        if (keep==0) throw new IOException("Variance target exceeds the fitted fraction " + cumulative[k-1]
                + ". Increase --components up to " + max + " or revise the target");
        if (tied) warnings.add("WARNING. Tied or near-zero variance makes individual axes unstable. "
                + "Compare the whole subspace before interpreting loadings or excluding components.");
        int[] all = IntStream.range(0,k).toArray();
        int[] retained = IntStream.range(0,keep).filter(j -> !exclude.contains(j+1)).toArray();
        if (retained.length==0) throw new IOException("No PCs remain. Check --variance-target and --exclude-pcs");
        if (!exclude.isEmpty() && exclude.last() > keep)
            warnings.add("WARNING. Some requested exclusions are already outside the variance prefix. Check retained PCs.");
        var projections = new Projections(a,fit.rotation(),k);
        projections.orient(orientation.equals("sample"),warnings);
        Path folder = Files.createDirectory(dir.resolve("results"));
        projections.writeScores(folder,all,retained,dtype.equals("float32"));
        writeFeatures(folder,input,fit.rotation(),all);
        try (var variance = output(folder,"variance.tsv","component","variance","variance_ratio","cumulative_ratio","retained")) {
            for (int j : all) variance.printRecord("PC"+(j+1),fit.variances()[j],fractions[j],cumulative[j],
                    j < keep && !exclude.contains(j+1));
        }
        manifest.put("engine","native-java");
        manifest.put("cells",n);
        manifest.put("genes",input.genes().size());
        manifest.put("selected_genes",p);
        manifest.put("gene_selection", column != null ? "column "+column : pins.containsKey("mask") ? "roster" : "all");
        manifest.put("components",k);
        manifest.put("total_variance",a.totalVariance);
        manifest.put("selected_components",Arrays.stream(retained).mapToObj(j -> "PC"+(j+1)).toList());
        manifest.put("selected_variance_ratio",Arrays.stream(retained).mapToDouble(j -> fractions[j]).sum());
        manifest.put("solver",fit.solver());
        manifest.put("covariance_products",fit.products());
        manifest.put("max_relative_residual",fit.maxRelativeResidual());
        manifest.put("orientation",orientation);
        manifest.put("score_dtype",dtype);
    }

    private static String[] header(String id, int[] pcs) {
        String[] columns = new String[pcs.length+1];
        columns[0] = id;
        for (int j=0;j<pcs.length;j++) columns[j+1] = "PC"+(pcs[j]+1);
        return columns;
    }

    private static void writeFeatures(Path folder, ScanpyPcaInput input, double[][] axes, int[] all)
            throws IOException {
        try (var mask = output(folder,"gene-mask.tsv","gene","selected");
             var loadings = output(folder,"loadings.tsv",header("gene",all))) {
            int pos = 0;
            Object[] row = new Object[all.length+1];
            for (int i=0;i<input.genes().size();i++) {
                row[0] = input.genes().get(i);
                boolean selected = pos < axes.length && input.selected()[pos] == i;
                mask.printRecord(row[0],selected);
                for (int j : all) row[j+1] = selected ? axes[pos][j] : 0.0;
                loadings.printRecord(row);
                if (selected) pos++;
            }
            if (pos != axes.length) throw new IOException("Selected features out of order");
        }
    }

    /** Stream cell scores. Only the sample-based sign convention requires an extra pass. */
    private static final class Projections {
        private final ScaterAssay a;
        private final double[][] axes;
        private final double[] base, score;

        Projections(ScaterAssay a, double[][] axes, int k) {
            this.a = a;
            this.axes = axes;
            base = new double[k];
            score = new double[k];
            for (int g=0;g<axes.length;g++)
                for (int j=0;j<k;j++) base[j] -= a.offset[g]*axes[g][j];
        }

        private double[] project(int cell) {
            System.arraycopy(base,0,score,0,base.length);
            for (int i=a.start[cell];i<a.start[cell+1];i++) {
                double[] loading = axes[a.index[i]];
                for (int j=0;j<score.length;j++) score[j] += a.values[i]*loading[j];
            }
            return score;
        }

        void orient(boolean sample, List<String> warnings) throws IOException {
            double[] min = new double[base.length], max = new double[base.length], pivot = new double[base.length];
            int rows = sample ? a.cells.size() : axes.length;
            for (int i=0;i<rows;i++) {
                double[] row = sample ? project(i) : axes[i];
                for (int j=0;j<pivot.length;j++) {
                    if (!Double.isFinite(row[j])) throw new IOException("Nonfinite PCA output. Rescale the input");
                    if (Math.abs(row[j]) > Math.abs(pivot[j])) pivot[j] = row[j];
                    min[j] = Math.min(min[j],row[j]);
                    max[j] = Math.max(max[j],row[j]);
                }
            }
            boolean ambiguous = false;
            for (int j=0;j<pivot.length;j++) {
                if (Math.abs(max[j]+min[j]) <= 1e-10*Math.abs(pivot[j])) ambiguous = true;
                if (pivot[j] < 0) {
                    base[j] = -base[j];
                    for (var axis : axes) axis[j] = -axis[j];
                }
            }
            if (ambiguous) warnings.add("WARNING. Opposite signs have tied pivot magnitudes. "
                    + "Check component signs before comparing loadings or scores across solvers.");
        }

        void writeScores(Path folder, int[] all, int[] retained, boolean single) throws IOException {
            try (var scores = output(folder,"scores.tsv",header("cell",all));
                 var selected = output(folder,"selected-scores.tsv",header("cell",retained))) {
                Object[] row = new Object[all.length+1], subset = new Object[retained.length+1];
                for (int c=0;c<a.cells.size();c++) {
                    row[0] = subset[0] = a.cells.get(c);
                    project(c);
                    for (int j : all) {
                        double value = single ? (float)score[j] : score[j];
                        if (!Double.isFinite(value))
                            throw new IOException("Nonfinite cell score. Check expression scale and --dtype");
                        row[j+1] = value;
                    }
                    for (int j=0;j<retained.length;j++) subset[j+1] = row[retained[j]+1];
                    scores.printRecord(row);
                    selected.printRecord(subset);
                }
            }
        }
    }
}
