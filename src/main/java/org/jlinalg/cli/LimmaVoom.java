/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.differential.VoomTransformation;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Prepared counts to voom weights and feature-specific weighted residuals. */
final class LimmaVoom {
    private LimmaVoom() {}

    static final String HELP = """
        limma-tools voom --counts TSV [--design TSV] [--libraries TSV] [--span adaptive|NUMBER]
          [--zero-library reject|median] [--keep TERM[,TERM...]] --out NEW_DIR
        Native Java. Use feature then samples for counts, sample then numeric terms for design,
        sample and library_size for effective depths. Keep exact sample order. Default design
        is (Intercept) alone. Adjusted values restore (Intercept) and any named --keep terms.
        Uses limma 3.68.5 adaptive span by default. Independent samples with no prior weights,
        offsets or between-array normalization. Use --request for original limma workflows.
        Read WARNINGS.md. SKIP3: restore unavailable files. FAIL2: check dimensions, depths,
        rank and numeric values, then retry with a new directory. See docs/literature/voom-native.md.
        """;

    record Matrix(List<String> ids, List<String> columns, double[][] values) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts = FollowupSupport.options(args, Set.of("counts","design","libraries","span","zero-library","keep","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See limma-tools voom --help.");
            return 2;
        }
        return execute("limma-tools","voom",opts,out,err,(dir, manifest, warnings) -> {
            Map<String,Pin> pins = new LinkedHashMap<>();
            for (String key : List.of("counts","design","libraries"))
                if (key.equals("counts") || opts.containsKey(key)) pins.put(key, input(opts,key));
            Matrix counts = matrix(pins.get("counts"), "feature", null);
            var samples = counts.columns();
            Matrix design = pins.containsKey("design") ? matrix(pins.get("design"), "sample", samples)
                    : new Matrix(samples, List.of("(Intercept)"), ones(samples.size()));
            Matrix libraries = pins.containsKey("libraries") ? matrix(pins.get("libraries"), "sample", samples) : null;
            String zero = opts.getOrDefault("zero-library","reject");
            if (!Set.of("median","reject").contains(zero) || (libraries != null && zero.equals("median")))
                throw new IOException("Choose reject or median for computed depths. Supplied library_size must be positive");
            String mode = opts.getOrDefault("span","adaptive");
            double span = mode.equals("adaptive") ? VoomTransformation.adaptiveSpan(counts.ids().size())
                    : number(mode, "span");
            boolean[] keep = effects(design,opts.get("keep"));
            double[] sizes = depths(counts,libraries,zero,dir,warnings);
            var model = new VoomTransformation(counts.values(),design.values(),sizes,span);
            if (model.residualDf() == 0)
                warnings.add("WARNING. Saturated design. limma uses unit weights without replication. "
                        + "No residual degrees of freedom remain. Review the design before inference.");
            write(dir,model,counts,design,keep);
            Map<String,String> hashes = new LinkedHashMap<>();
            for (var entry : pins.entrySet()) {
                Pin pin = entry.getValue();
                pin.check();
                if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                    throw new IOException("Input changed during analysis: " + pin.path());
                pin.check();
                hashes.put(entry.getKey(),pin.sha256());
            }
            manifest.put("voom_inputs_sha256",hashes);
            manifest.put("profile","native voom, limma 3.68.5 dense independent observations");
            manifest.put("features",counts.ids().size());
            manifest.put("samples",samples.size());
            manifest.put("residual_df",model.residualDf());
            manifest.put("span",model.span());
            manifest.put("trend_features",model.trendFeatures().length);
            var restored = new ArrayList<String>();
            for (int i = 0; i < keep.length; i++) if (keep[i]) restored.add(design.columns().get(i));
            manifest.put("restored_effects",restored);
        });
    }

    private static double[][] ones(int n) {
        double[][] x = new double[n][1];
        for (var row : x) row[0] = 1;
        return x;
    }

    private static void checkId(String value) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check empty IDs, surrounding whitespace and control characters");
    }

    private static Matrix matrix(Pin file, String key, List<String> expected) throws IOException {
        return readMatrix(file, key, expected, key.equals("feature"));
    }

    static Matrix numericMatrix(Pin file, String key, List<String> expected) throws IOException {
        return readMatrix(file, key, expected, false);
    }

    private static Matrix readMatrix(Pin file, String key, List<String> expected, boolean counts) throws IOException {
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var reader = FollowupSupport.textReader(file.path()); var parser = format.parse(reader)) {
            var header = parser.getHeaderNames();
            if (header.size() < 2 || !header.get(0).equals(key))
                throw new IOException("Require " + key + " in the first column of " + file.path());
            if (new HashSet<>(header).size() != header.size()) throw new IOException("Duplicate input column");
            var columns = List.copyOf(header.subList(1,header.size()));
            for (String label : columns) checkId(label);
            var ids = new LinkedHashSet<String>();
            var rows = new ArrayList<double[]>();
            for (var record : parser) {
                String id = field(record,key);
                checkId(id);
                int i = rows.size();
                if (expected != null && (i >= expected.size() || !id.equals(expected.get(i))))
                    throw new IOException("Match " + key + " IDs and order at " + id + " in " + file.path());
                if (!ids.add(id)) throw new IOException("Duplicate " + key + " " + id);
                if (ids.size() > 1_000_000 || (long)ids.size() * columns.size() > 50_000_000)
                    throw new IOException("Matrix exceeds one million rows or 50 million cells. Do not truncate");
                double[] row = new double[columns.size()];
                for (int j = 0; j < row.length; j++) {
                    row[j] = number(record.get(j+1),columns.get(j));
                    if (counts && row[j] < 0) throw new IOException("Negative count for " + id);
                }
                rows.add(row);
            }
            if (ids.isEmpty() || (expected != null && expected.size() != ids.size()))
                throw new IOException("Empty or incomplete input " + file.path());
            return new Matrix(List.copyOf(ids),columns,rows.toArray(double[][]::new));
        }
    }

    private static boolean[] effects(Matrix design, String requested) throws IOException {
        var names = design.columns();
        if (names.contains("feature")) throw new IOException("The coefficient table reserves the name feature");
        boolean[] keep = new boolean[names.size()];
        int intercept = names.indexOf("(Intercept)");
        if (intercept >= 0) {
            for (double[] row : design.values()) if (row[intercept] != 1)
                throw new IOException("The (Intercept) column must contain ones");
            keep[intercept] = true;
        }
        if (requested != null) for (String name : requested.split(",",-1)) {
            int at = names.indexOf(name);
            if (at < 0 || keep[at]) throw new IOException("Unknown or already restored design term " + name);
            keep[at] = true;
        }
        return keep;
    }

    private static double[] depths(Matrix counts, Matrix supplied, String zero, Path dir, List<String> warnings)
            throws IOException {
        if (supplied != null && !supplied.columns().equals(List.of("library_size")))
            throw new IOException("Expected columns sample and library_size");
        double[] totals = new double[counts.columns().size()];
        for (var row : counts.values()) for (int j = 0; j < totals.length; j++) totals[j] += row[j];
        double[] sorted = totals.clone();
        Arrays.sort(sorted);
        double median = sorted[(sorted.length - 1)/2]/2 + sorted[sorted.length/2]/2;
        double[] sizes = new double[totals.length];
        int replaced = 0;
        try (var writer = output(dir,"libraries.tsv","sample","observed_total","library_size","source")) {
            for (int i = 0; i < totals.length; i++) {
                String label = counts.columns().get(i);
                String source = supplied == null ? "total" : "supplied";
                sizes[i] = supplied == null ? totals[i] : supplied.values()[i][0];
                if (sizes[i] == 0 && zero.equals("median")) {
                    sizes[i] = median;
                    source = "median";
                    replaced++;
                }
                if (!Double.isFinite(totals[i]) || !Double.isFinite(sizes[i]) || sizes[i] <= 0)
                    throw new IOException("Check library depth for " + label + ". Require a positive effective library size");
                writer.printRecord(label,totals[i],sizes[i],source);
            }
        }
        if (supplied != null && sorted[0] == 0) warnings.add("WARNING. An empty library has a supplied positive depth. Check libraries.tsv before analysis.");
        if (replaced > 0) warnings.add("WARNING. Applied the requested median library depth to " + replaced
                + " empty libraries. Review libraries.tsv. Counts remain zero.");
        return sizes;
    }

    private static String[] header(List<String> names) {
        String[] columns = new String[names.size()+1];
        columns[0] = "feature";
        for (int i = 0; i < names.size(); i++) columns[i+1] = names.get(i);
        return columns;
    }

    private static void writeRow(TableWriter writer, String feature, double[] data) throws IOException {
        Object[] values = new Object[data.length+1];
        values[0] = feature;
        for (int j = 0; j < data.length; j++) values[j+1] = data[j];
        writer.printRecord(values);
    }

    private static void write(Path dir, VoomTransformation model, Matrix counts, Matrix design, boolean[] keep)
            throws IOException {
        try (var trend = output(dir,"trend.tsv","feature","mean_log_count","fitted_root_sd")) {
            int[] order = model.trendFeatures();
            double[] x = model.trendLocations(), y = model.trendFitted();
            for (int j = 0; j < order.length; j++) trend.printRecord(counts.ids().get(order[j]),x[j],y[j]);
        }
        String[] names = header(counts.columns());
        try (var logs = output(dir,"logcpm.tsv",names);
                var weights = output(dir,"weights.tsv",names);
                var beta = output(dir,"coefficients.tsv",header(design.columns()));
                var residuals = output(dir,"residuals.tsv",names);
                var adjusted = output(dir,"adjusted.tsv",names)) {
            for (int i = 0; i < counts.values().length; i++) {
                String id = counts.ids().get(i);
                try {
                    var row = model.transform(counts.values()[i],keep);
                    writeRow(logs,id,row.logCpm());
                    writeRow(weights,id,row.weights());
                    writeRow(beta,id,row.coefficients());
                    writeRow(residuals,id,row.residuals());
                    writeRow(adjusted,id,row.adjusted());
                } catch (IllegalArgumentException e) {
                    throw new IOException("Check feature " + id + ". " + e.getMessage(), e);
                }
            }
        }
    }
}
