/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** GenoPred PC scaling, multinomial projection and the separate R039 MCS sample filter. */
final class GenoPredCli {
    private GenoPredCli() {}

    private static final String HELP = """
            genopred project --reference REF.tsv --target TARGET.tsv --out NEW
              (--coefficients FIT.tsv | --rscript RSCRIPT --seed INT [--timeout SECONDS])
              [--pcs 6] [--threshold 0.95|off | --mcs-group LABEL]
            Use anonymous FID IID and PC1 ... PC6 scored in the same reference basis.
            Reference needs POP. FIT contains POP intercept and slopes PC1 ... PC6.
            With --mcs-group, add SEX_MISMATCH and EXCESS_HET (0 or 1) and MISSING
            (fraction) to target. Select the requested group within four SD on PC1.
            SKIP3. Restore files or install R with caret and glmnet for fitting.
            FAIL2. Check PC order, labels, QC fields and nonconstant reference scores.
            See docs/genopred.md for projection inputs and limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("project")) throw new IllegalArgumentException("Use genopred project");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("reference", "target", "coefficients", "pcs", "threshold", "mcs-group",
                            "rscript", "seed", "timeout", "out"));
            return VariantScoreAnalysis.execute("genopred", "project", opts, out, err,
                    (dir, manifest, warnings) -> project(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See genopred --help.");
            return 2;
        }
    }

    record Key(String fid, String iid) {}
    record Row(Key id, String group, double[] pc, String exclusions) {}
    record Scale(double mean, double sd) {}
    record Fit(double intercept, double[] slopes) {}

    private static void project(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        int n = FollowupSupport.integer(opts, "pcs", 6, 4, 512);
        String selected = opts.get("mcs-group");
        if (selected != null && opts.containsKey("threshold"))
            throw new IOException("Remove --threshold when applying the MCS group filter");
        boolean unthresholded = selected != null || "off".equals(opts.get("threshold"));
        double threshold = unthresholded ? -1 : fraction(opts.getOrDefault("threshold", "0.95"), "threshold");
        boolean replay = opts.containsKey("coefficients");
        if (replay && (opts.containsKey("seed") || opts.containsKey("rscript") || opts.containsKey("timeout")))
            throw new IOException("Choose either --coefficients or R fitting options");
        Pin reference = input(opts, "reference"), target = input(opts, "target");
        var panel = read(reference.path(), n, true, false);
        var cohort = read(target.path(), n, false, selected != null);
        var groups = new TreeMap<String,Integer>();
        for (Row row : panel) groups.merge(row.group, 1, Integer::sum);
        if (groups.size() < 3) throw new IOException("Provide at least three multinomial reference groups");
        if (selected != null && !groups.containsKey(selected))
            throw new IOException("--mcs-group must name a reference POP");
        if (selected != null && groups.size() != 5)
            throw new IOException("The MCS profile requires five reference groups");

        try (var table = output(dir, "scale.tsv", "Param", "Mean", "SD")) {
            for (int col = 0; col < n; col++) {
                Scale s = scale(panel, col, "reference PC" + (col+1));
                table.printRecord("PC" + (col+1), s.mean, s.sd);
                for (Row r : panel) r.pc[col] = round3(z(r.pc[col], s));
                for (Row r : cohort) r.pc[col] = round3(z(r.pc[col], s));
            }
        }
        Path coefficients;
        if (replay) {
            Pin supplied = input(opts, "coefficients");
            coefficients = dir.resolve("coefficients.tsv");
            Files.copy(supplied.path(), coefficients);
            supplied.check();
            meta.put("coefficients_sha256", supplied.sha256());
        } else {
            if (Collections.min(groups.values()) < 5)
                throw new IOException("Provide at least five reference records per POP for five-fold training");
            panel.sort(Comparator.comparing((Row r) -> r.id.fid).thenComparing(r -> r.id.iid));
            coefficients = GenoPredFit.fit(opts, dir, panel, meta, warnings);
        }
        var model = model(coefficients, n);
        if (!model.keySet().equals(groups.keySet()))
            throw new IOException("Match coefficient POP labels exactly to reference POP labels");
        score(dir, cohort, model, threshold, selected, meta, warnings);
        reference.check();
        target.check();
        meta.put("reference_sha256", reference.sha256());
        meta.put("target_sha256", target.sha256());
        meta.put("training", replay ? "supplied-coefficients" : "caret-glmnet");
        meta.put("pcs", n);
        meta.put("reference_counts", groups);
        meta.put("probability_threshold", unthresholded ? "off" : threshold);
        meta.put("target_records", cohort.size());
    }

    private static double fraction(String field, String name) throws IOException {
        double value = number(field, name);
        if (value < 0 || value > 1) throw new IOException("Use a fraction in [0,1] for " + name);
        return value;
    }

    private static String qc(CSVRecord row) throws IOException {
        var reasons = new StringJoiner(",");
        for (String name : List.of("SEX_MISMATCH", "EXCESS_HET")) {
            String flag = field(row, name);
            if ("1".equals(flag)) reasons.add(name);
            else if (!"0".equals(flag)) throw new IOException("Use 0 or 1 for " + name);
        }
        if (fraction(field(row, "MISSING"), "MISSING") > 0.02) reasons.add("MISSING");
        return reasons.toString();
    }

    private static String group(CSVRecord row) throws IOException {
        String label = field(row, "POP");
        if (!label.matches("[A-Za-z][A-Za-z0-9_.]*"))
            throw new IOException("Use POP labels starting with a letter and containing letters, digits, _ or .");
        return label;
    }

    private static String id(CSVRecord row, String name) throws IOException {
        String value = field(row, name);
        if (value.codePoints().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("Use anonymous " + name + " values without whitespace");
        return value;
    }

    private static String[] header(int n, String... initial) {
        String[] result = Arrays.copyOf(initial, initial.length + n);
        for (int i = 0; i < n; i++) result[initial.length + i] = "PC" + (i + 1);
        return result;
    }

    private static double[] vector(CSVRecord row, int n) throws IOException {
        double[] pc = new double[n];
        for (int c = 0; c < n; c++) {
            String name = "PC" + (c + 1);
            pc[c] = number(field(row, name), name);
        }
        return pc;
    }

    private static List<Row> read(Path p, int n, boolean training, boolean mcs) throws IOException {
        var rows = new ArrayList<Row>();
        var ids = new HashSet<Key>();
        String[] required = training ? header(n, "FID", "IID", "POP") :
                mcs ? header(n, "FID", "IID", "SEX_MISMATCH", "EXCESS_HET", "MISSING") :
                header(n, "FID", "IID");
        try (var table = open(p, required)) {
            for (var row : table) {
                var key = new Key(id(row, "FID"), id(row, "IID"));
                if (!ids.add(key)) throw new IOException("Duplicate FID/IID pair in " + p);
                rows.add(new Row(key, training ? group(row) : null, vector(row, n), mcs ? qc(row) : ""));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply records in " + p);
        return rows;
    }

    private static Map<String,Fit> model(Path file, int n) throws IOException {
        var groups = new TreeMap<String,Fit>();
        try (var table = open(file, header(n, "POP", "intercept"))) {
            if (table.getHeaderNames().size() != n + 2)
                throw new IOException("Supply only POP, intercept and the requested PC columns in coefficients");
            for (var row : table) {
                Fit fit = new Fit(number(field(row, "intercept"), "intercept"), vector(row, n));
                if (groups.put(group(row), fit) != null) throw new IOException("Duplicate POP in coefficients");
            }
        }
        return groups;
    }

    static Scale scale(List<Row> rows, int column, String name) throws IOException {
        if (rows.size() < 2) throw new IOException("Need at least two scores for " + name);
        double mean = rows.stream().mapToDouble(row -> row.pc[column]).average().orElseThrow();
        double sum = 0;
        for (Row row : rows) {
            double d = row.pc[column] - mean;
            sum += d * d;
        }
        double sd = Math.sqrt(sum / (rows.size() - 1));
        if (!(sd > 0 && Double.isFinite(sd))) throw new IOException("Check zero or invalid SD for " + name);
        return new Scale(mean, sd);
    }

    private static double z(double x, Scale scale) throws IOException {
        double value = (x - scale.mean) / scale.sd;
        if (!Double.isFinite(value)) throw new IOException("Rescale scores to avoid numerical overflow");
        return value;
    }

    // R fround compares distances to adjacent decimal values, resolving exact ties to even.
    static double round3(double value) {
        double x = Math.abs(value);
        if (x >= 1e13) return value;
        double below = Math.floor(x * 1000);
        double lo = below / 1000, hi = (below + 1) / 1000;
        double dl = x - lo, dh = hi - x;
        return Math.copySign(dh < dl || dh == dl && below % 2 != 0 ? hi : lo, value);
    }

    static double[] probabilities(double[] pc, Collection<Fit> model) throws IOException {
        double[] result = new double[model.size()];
        int i = 0;
        double max = Double.NEGATIVE_INFINITY;
        for (Fit fit : model) {
            double score = fit.intercept;
            for (int k = 0; k < pc.length; k++) score += fit.slopes[k] * pc[k];
            if (!Double.isFinite(score)) throw new IOException("Check PC and coefficient ranges for overflow");
            result[i++] = score;
            max = Math.max(max, score);
        }
        double total = 0;
        for (int k = 0; k < result.length; k++) total += result[k] = Math.exp(result[k] - max);
        for (int k = 0; k < result.length; k++) result[k] = round3(result[k] / total);
        return result;
    }

    private static void score(Path dir, List<Row> rows, Map<String,Fit> model, double threshold, String selected,
                              Map<String,Object> meta, List<String> warnings) throws IOException {
        var eligible = new ArrayList<Row>();
        String[] labels = model.keySet().toArray(String[]::new);
        int unassigned = 0, ties = 0, excluded = 0;
        try (var probabilities = output(dir, "probabilities.tsv", "FID", "IID", "POP", "prob", "assigned");
             var scores = output(dir, "scaled.tsv", header(rows.get(0).pc.length, "FID", "IID"));
             var keep = output(dir, "keep.tsv", "FID", "IID", "POP")) {
            for (Row r : rows) {
                if (!r.exclusions.isEmpty()) {
                    excluded++;
                    continue;
                }
                Object[] line = new Object[r.pc.length + 2];
                line[0] = r.id.fid;
                line[1] = r.id.iid;
                for (int c = 0; c < r.pc.length; c++) line[c+2] = r.pc[c];
                scores.printRecord(line);
                double[] p = probabilities(r.pc, model.values());
                double max = Arrays.stream(p).max().orElseThrow();
                int matches = 0;
                for (int k = 0; k < p.length; k++) {
                    boolean assigned = p[k] == max && max > threshold;
                    probabilities.printRecord(r.id.fid, r.id.iid, labels[k], p[k], assigned);
                    if (assigned) {
                        matches++;
                        keep.printRecord(r.id.fid, r.id.iid, labels[k]);
                        if (labels[k].equals(selected)) eligible.add(r);
                    }
                }
                if (matches == 0) unassigned++;
                if (matches > 1) ties++;
            }
        }
        meta.put("unassigned", unassigned);
        meta.put("multiple_assignments", ties);
        if (ties > 0) warnings.add("WARNING. " + ties + " target rows have tied maxima after rounding. "
                + "Inspect all assigned labels in keep.tsv before using overlapping groups.");
        if (unassigned > 0) warnings.add("WARNING. " + unassigned + " rows did not exceed the rounded probability "
                + "cutoff. Review probabilities.tsv and the chosen --threshold before analysis.");
        if (selected == null) return;
        meta.put("mcs_group", selected);
        meta.put("sample_qc_excluded", excluded);
        meta.put("assigned_before_pc1_filter", eligible.size());
        Scale pc1 = scale(eligible, 0, "selected target group PC1 after sample QC");
        meta.put("assigned_pc1_mean", pc1.mean);
        meta.put("assigned_pc1_sd", pc1.sd);
        int kept = 0;
        Set<Key> ids = new HashSet<>();
        for (Row row : eligible) ids.add(row.id);
        try (var qc = output(dir, "mcs.tsv", "FID", "IID", "PC1_z", "include", "reason")) {
            for (Row row : rows) {
                if (ids.contains(row.id)) {
                    double value = z(row.pc[0], pc1);
                    boolean pass = Math.abs(value) < 4;
                    if (pass) kept++;
                    qc.printRecord(row.id.fid, row.id.iid, value, pass, pass ? "PASS" : "PC1_OUTLIER");
                } else {
                    String reason = row.exclusions.isEmpty() ? "OTHER_GROUP" : row.exclusions;
                    qc.printRecord(row.id.fid, row.id.iid, "NA", false, reason);
                }
            }
        }
        meta.put("mcs_included", kept);
        warnings.add("WARNING. Use include=true in mcs.tsv for the final filter. The PC1 mean and sample SD "
                + "use the assigned, QC-passing target group. Confirm this assumption against your protocol.");
    }
}
