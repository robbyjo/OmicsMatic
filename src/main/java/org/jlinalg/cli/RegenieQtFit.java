/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import static org.jlinalg.cli.FollowupSupport.*;

/** Native single-trait step 1 for autosomal BED. */
final class RegenieQtFit {
    private RegenieQtFit() {}

    private static final Set<String> OPTIONS = Set.of("method", "format", "genotypes", "allele-order",
            "genome-build", "phenotypes", "phenotype-columns", "covariates", "covariate-columns",
            "categorical", "block-size", "folds", "rint", "binary-coding", "out");
    private static final MathContext LOCO_PRECISION = new MathContext(6, RoundingMode.HALF_EVEN);

    static int run(Map<String,String> options, PrintStream out, PrintStream err) {
        return VariantScoreAnalysis.execute("regenie-tools", options.get("method"), options, out, err,
                (dir, manifest, warnings) -> fit(options, dir, manifest, warnings));
    }

    private static void fit(Map<String,String> o, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        boolean binary = "bt-fit-java".equals(o.get("method"));
        for (String option : o.keySet())
            if (!OPTIONS.contains(option) || option.equals(binary ? "rint" : "binary-coding"))
                throw new IOException("--" + option + " is unused for " + o.get("method"));
        if (binary && !Set.of("0/1", "1/2").contains(required(o, "binary-coding")))
            throw new IOException("Declare --binary-coding 0/1 or 1/2");
        if (!o.getOrDefault("format", "bed").equals("bed"))
            throw new IOException("Native fitting requires --format bed");
        if (!Set.of("b37", "b38").contains(required(o, "genome-build")))
            throw new IOException("Declare --genome-build b37 or b38");
        String order = required(o, "allele-order");
        if (!Set.of("first", "last").contains(order))
            throw new IOException("Choose --allele-order first or last");
        String trait = required(o, "phenotype-columns");
        if (RegenieToolsCli.names(trait).size() != 1)
            throw new IOException("Choose one phenotype per fit");
        if (o.containsKey("covariates") != o.containsKey("covariate-columns")
                || o.containsKey("categorical") && !o.containsKey("covariates"))
            throw new IOException("Supply --covariates and --covariate-columns together before --categorical");
        int blockSize = integer(o, "block-size", 100, 1, Integer.MAX_VALUE);
        boolean rint = bool(o, "rint", false);
        var hashes = new LinkedHashMap<Path,String>();
        Path prefix = Path.of(required(o, "genotypes")).toAbsolutePath().normalize();
        for (String ext : List.of(".bed", ".bim", ".fam")) {
            var pin = AnalysisFileSupport.Pin.read(Path.of(prefix + ext));
            hashes.put(pin.path(), pin.sha256());
        }
        var bed = RegenieInputs.inspect("bed", prefix, null);
        var panel = blocks(bed, blockSize);
        var normalized = new LinkedHashMap<>(o);
        for (String option : List.of("phenotypes", "covariates")) {
            if (option.equals("covariates") && !o.containsKey(option)) continue;
            Path path = RegenieQtData.pin(o, option, hashes);
            normalized.put(option, path.toString());
        }
        normalized.put("trait", binary ? "binary" : "quantitative");
        normalized.put("missing", "complete");
        var notices = new LinkedHashSet<String>();
        var model = RegenieToolsCli.prepareFit(normalized, dir, hashes, notices);
        warnings.addAll(notices);
        var data = RegenieQtData.forFit(bed, trait, dir,
                RegenieToolsCli.strings(model.get("covariate_columns")),
                RegenieToolsCli.strings(model.get("categorical")), rint, o.get("binary-coding"), warnings);
        int n = data.indices().length;
        int folds = integer(o, "folds", 5, 2, n);
        if (folds > n) throw new IOException("Choose --folds no greater than the number of complete samples");
        if (n != bed.sampleKeys().size())
            warnings.add("COMPLETE CASES. Folds use the retained FAM order after exclusions. Use this same "
                    + "prefiltered cohort when comparing to an external fit. Check folds.tsv.");
        if (!binary && Arrays.stream(data.y()).distinct().limit(3).count() < 3)
            throw new IOException("Require at least three observed values for this quantitative fit");
        var basis = RegenieQt.basis(data.covariates(), n);
        boolean loo = binary && n < RegenieBtFit.LOO_THRESHOLD;
        double[] raw = binary ? data.y().clone() : null;
        if (binary) {
            model.put("requested_folds", folds);
            if (loo) {
                folds = n;
                warnings.add("LEAVE-ONE-OUT. Fewer than 5000 complete samples. REGENIE uses one fold "
                        + "per sample. Check folds.tsv before reusing the model.");
            }
            RegenieBtFit.prepare(data.y(), basis, folds, loo, manifest);
        } else if (RegenieQt.quantitative(data, basis, manifest, warnings) < 1e-6)
            throw new IOException("Residual phenotype SD below 1e-6. Review covariates and trait scale");
        int markers = Math.toIntExact(bed.variants());
        int columns = Math.multiplyExact(panel.size(), RegenieRidge.GRID_SIZE);
        int largest = panel.stream().mapToInt(Block::size).max().orElseThrow();
        checkWorkspace(n, largest, columns, loo ? 1 : folds, binary, basis.size());
        double[][] stack = new double[columns][];
        int[] chrom = new int[columns];
        int col = 0;
        try (var stream = new BufferedInputStream(Files.newInputStream(bed.files().get(0)));
             var report = VariantScoreAnalysis.output(dir, "blocks.tsv", "block", "chromosome",
                     "first_marker", "last_marker", "markers", "mean_imputed_calls")) {
            stream.skipNBytes(3);
            byte[] packed = new byte[(int)((bed.sampleKeys().size() + 3L) / 4)];
            for (Block block : panel) {
                double[][] genotypes = new double[block.size()][n];
                long missing = 0;
                for (int j = 0; j < block.size(); j++) {
                    if (stream.readNBytes(packed, 0, packed.length) != packed.length)
                        throw new IOException("Incomplete BED at BIM row " + (block.first() + j));
                    missing += standardize(genotypes[j], packed, data.indices(), order.equals("first"),
                            basis, block.first() + j);
                }
                report.printRecord(1 + col / RegenieRidge.GRID_SIZE, block.chromosome(), block.first(),
                        block.first() + block.size() - 1, block.size(), missing);
                var predictors = loo ? RegenieRidge.leaveOneOut(genotypes, data.y(), markers)
                        : RegenieRidge.block(genotypes, data.y(), markers, folds);
                for (double[] predictor : predictors) {
                    chrom[col] = block.chromosome();
                    stack[col++] = predictor;
                }
            }
            if (stream.read() != -1) throw new IOException("Extra BED rows after the selected BIM panel");
        }
        var result = binary ? RegenieBtFit.combine(stack, chrom, raw, basis, folds, loo)
                : RegenieRidge.combine(stack, chrom, data.y(), folds);
        Map<String,Integer> sorted = new TreeMap<>();
        try (var report = VariantScoreAnalysis.output(dir, "folds.tsv", "fam_row", "FID_IID", "fold")) {
            for (int f = 0; f < folds; f++) {
                int end = RegenieRidge.boundary(n, folds, f + 1);
                for (int i = RegenieRidge.boundary(n, folds, f); i < end; i++) {
                    String key = bed.sampleKeys().get(data.indices()[i]);
                    sorted.put(key, i);
                    report.printRecord(data.indices()[i] + 1, key, f + 1);
                }
            }
        }
        if (sorted.size() != n) throw new IOException("Duplicate prediction keys after sample selection");
        model.put("engine", "OmicsMatic-Java");
        model.put("method", o.get("method"));
        model.put("block_size", blockSize);
        model.put("blocks", panel.size());
        model.put("folds", folds);
        model.put("complete_samples", n);
        model.put("markers", markers);
        model.put("fit_panel_sha256", hashes.get(bed.files().get(0)));
        try (var cv = VariantScoreAnalysis.output(dir, "cv.tsv", "h2", "penalty", binary ? "mean_nll" : "mse", "selected")) {
            for (var row : result.candidates()) {
                cv.printRecord(row.h2(), row.penalty(), row.loss(), row.selected());
                if (row.selected()) model.put("selected_h2", row.h2());
            }
        }
        Files.createDirectory(dir.resolve("predictions"));
        String file = "predictions/p0.loco";
        writePredictions(dir.resolve(file), sorted, result.loco());
        Files.writeString(dir.resolve("predictions.list"), trait + " " + file + "\n");
        var sources = new LinkedHashMap<String,String>();
        for (var entry : hashes.entrySet()) {
            if (!hash(entry.getKey()).equals(entry.getValue()))
                throw new IOException("Fit input changed during analysis " + entry.getKey());
            sources.put(entry.getKey().toString(), entry.getValue());
        }
        manifest.put("fit_inputs_sha256", sources);
        manifest.put("implementation", "Java " + model.get("trait") + " step 1, REGENIE 4.1.3 default ridge grids");
        manifest.put("fold_assignment", loo ? "Leave one complete sample out"
                : "Complete FAM order, last fold receives the remainder");
        RegenieToolsCli.finishModel(dir, model, List.of(trait), Map.of(trait, sorted.keySet()), manifest);
    }

    private record Block(int chromosome, int first, int size) {}

    private static List<Block> blocks(RegenieInputs.Genotypes bed, int blockSize) throws IOException {
        var blocks = new ArrayList<Block>();
        int chr = 0, first = 1, count = 0, total = 0;
        try (var bim = Files.newBufferedReader(bed.files().get(1))) {
            for (String line; (line = bim.readLine()) != null;) {
                String[] fields = line.strip().split("\\s+");
                if (fields.length != 6 || !fields[0].matches("[1-9]|1[0-9]|2[0-2]"))
                    throw new IOException("Require autosomal BIM chromosomes 1 through 22");
                if (RegenieQt.unknown(fields[4]) || RegenieQt.unknown(fields[5])
                        || fields[4].equals(fields[5]))
                    throw new IOException("Require two distinct resolved alleles at " + fields[1]);
                int current = Integer.parseInt(fields[0]);
                if (current < chr) throw new IOException("Sort the BED fileset in ascending chromosome order");
                if (count > 0 && (chr != current || count == blockSize)) {
                    blocks.add(new Block(chr, first, count));
                    first += count;
                    count = 0;
                }
                count++;
                total++;
                chr = current;
            }
        }
        if (count > 0) blocks.add(new Block(chr, first, count));
        if (total != bed.variants() || blocks.isEmpty() || blocks.get(0).chromosome() == chr)
            throw new IOException("LOCO fitting needs a stable BED panel with at least two autosomes");
        return blocks;
    }

    // Include the dense level-1 stack, one level-0 block, three lower triangles,
    // per-fold coefficients, and room for the LOCO matrix and working vectors.
    private static void checkWorkspace(int n, int largest, int columns, int folds,
                                       boolean binary, int rank) throws IOException {
        double size = binary ? Math.max(Math.max(largest, columns), rank)
                : Math.min(n, Math.max(largest, columns));
        double bytes = 8 * (n * (80.0 + columns + largest) + 1.5 * size * size
                + (double)folds * columns * RegenieRidge.GRID_SIZE) + 128 * (size + columns + (double)folds);
        Runtime vm = Runtime.getRuntime();
        long used = vm.totalMemory() - vm.freeMemory();
        if (bytes > (vm.maxMemory() - used) * 0.75)
            throw new IOException("Insufficient Java heap for the fitted panel (estimated workspace "
                    + (long)Math.ceil(bytes / 1048576) + " MiB). Increase -Xmx or use the original low-memory fit");
    }

    private static int standardize(double[] x, byte[] packed, int[] selected, boolean first,
                                   List<double[]> basis, int marker) throws IOException {
        int called = 0;
        double sum = 0;
        for (int i = 0; i < selected.length; i++) {
            x[i] = RegenieQt.dosage(packed, selected[i], first);
            if (x[i] >= 0) {
                sum += x[i];
                called++;
            }
        }
        if (called == 0) throw new IOException("No observed calls at BIM row " + marker);
        double mean = sum / called;
        for (int i = 0; i < x.length; i++) x[i] = x[i] < 0 ? 0 : x[i] - mean;
        RegenieQt.project(x, basis);
        RegenieQt.project(x, basis);
        double scale = Math.sqrt(RegenieQt.dot(x, x) / (x.length - basis.size()));
        if (!(scale >= 1e-6) || !Double.isFinite(scale))
            throw new IOException("No stable residual genotype variation at BIM row " + marker
                    + ". Check for monomorphic or covariate-dependent markers");
        for (int i = 0; i < x.length; i++) x[i] /= scale;
        return x.length - called;
    }

    private static void writePredictions(Path path, Map<String,Integer> sorted, double[][] loco) throws IOException {
        try (var writer = Files.newBufferedWriter(path)) {
            writer.write("FID_IID");
            for (String key : sorted.keySet()) writer.write(" " + key);
            writer.write('\n');
            for (int chr = 0; chr < loco.length; chr++) {
                writer.write(Integer.toString(chr + 1));
                for (int index : sorted.values()) {
                    double value = loco[chr][index];
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite LOCO prediction");
                    // Step 2 consumes the six significant digits in the original interchange file.
                    writer.write(' ');
                    writer.write(BigDecimal.valueOf(value).round(LOCO_PRECISION).stripTrailingZeros().toString());
                }
                writer.write('\n');
            }
        }
    }
}
