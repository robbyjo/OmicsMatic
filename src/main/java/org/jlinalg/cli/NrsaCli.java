/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P163. Anonymous gene-body count comparisons and time of first detected change. */
final class NrsaCli {
    private NrsaCli() {}

    private static final String HELP = """
            nrsa compare --input COUNTS.tsv --samples GROUPS.tsv --rscript EXE --r-libraries DIR [--size-factors SF.tsv] --out NEW
            nrsa first-change --hour1 GB1.tsv --hour4 GB4.tsv --hour12 GB12.tsv --out NEW
            Supply preselected anonymous human gene-body integer counts (gene, sample IDs) and sample,condition
            TSV with control and test replicates. Use the platform path separator for multiple R libraries.
            Requires private R 4.6.1 + DESeq2 1.52.0 for compare. Optional size_factor values are divisors.
            first-change reads gene, log2FoldChange and padj from three gb_change.tsv files.
            P163 figure rules use adjusted P < 0.05 and < 0.10. See docs/literature/nrsa.md.
            SKIP3 indicates missing prerequisites. FAIL2 indicates invalid data or failed inference.
            """;
    private static final double MAIN = .05, EXTENDED = .10;
    private static final int[] HOURS = {1, 4, 12};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = switch (args[0]) {
                case "compare" -> Set.of("input", "samples", "rscript", "r-libraries", "size-factors", "out");
                case "first-change" -> Set.of("hour1", "hour4", "hour12", "out");
                default -> throw new IllegalArgumentException("Use nrsa compare or first-change");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("nrsa", args[0], opts, out, err, (dir, manifest, warnings) -> {
                manifest.put("main_strict_padj", MAIN);
                manifest.put("extended_strict_padj", EXTENDED);
                if (args[0].equals("compare")) compare(opts, dir, manifest, warnings);
                else firstChange(opts, dir, manifest, warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See nrsa --help.");
            return 2;
        }
    }

    private static void compare(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Pin input = input(opts, "input"), samples = input(opts, "samples");
        int control = 0, test = 0;
        var ids = new LinkedHashSet<String>();
        try (var table = open(samples.path(), "sample", "condition")) {
            if (!table.getHeaderNames().equals(List.of("sample", "condition")))
                throw new IOException("Require exactly sample and condition columns");
            for (var row : table) {
                if (!ids.add(field(row, "sample"))) throw new IOException("Duplicate sample");
                switch (field(row, "condition")) {
                    case "control" -> control++;
                    case "test" -> test++;
                    default -> throw new IOException("Expected control or test in condition");
                }
            }
        }
        if (control < 2 || test < 2) throw new IOException("Supply at least two independent replicates per group");
        if (control != 2 || test != 2) warnings.add("The comparison uses a different replicate count from P163.");
        manifest.put("control_replicates", control);
        manifest.put("test_replicates", test);
        manifest.put("counts_sha256", input.sha256());
        manifest.put("samples_sha256", samples.sha256());
        Pin factors = opts.containsKey("size-factors") ? input(opts, "size-factors") : null;
        if (factors != null) manifest.put("size_factors_sha256", factors.sha256());
        manifest.put("normalization", factors == null ? "ratio" : "supplied_divisors");
        manifest.put("engine", Deseq2Contracts.PROFILE);

        String rscript = FollowupSupport.required(opts, "rscript");
        var libraries = new ArrayList<String>();
        for (String value : FollowupSupport.required(opts, "r-libraries").split(Pattern.quote(File.pathSeparator), -1)) {
            if (value.isBlank()) throw new IOException("Empty R library path");
            libraries.add(Path.of(value).toAbsolutePath().normalize().toString());
        }
        var request = new LinkedHashMap<String,Object>();
        request.put("schema_version", 1);
        request.put("mode", "ANALYZE");
        request.put("profile", Deseq2Contracts.PROFILE);
        request.put("out", "inference");
        request.put("counts", input.path().toString());
        request.put("samples", samples.path().toString());
        if (factors != null) request.put("size_factors", factors.path().toString());
        request.put("variables", List.of(Map.of("name", "condition", "kind", "factor", "levels", List.of("control", "test"))));
        request.put("design", Map.of("intercept", true, "terms", List.of(List.of("condition"))));
        request.put("fit", Map.of("test", "Wald", "fit_type", "parametric", "size_factor_type", "ratio"));
        var selector = Map.of("kind", "factor", "factor", "condition", "numerator", "test", "denominator", "control");
        request.put("results", List.of(Map.of("id", "gb", "selector", selector, "alpha", EXTENDED)));
        request.put("seed", 9221);
        request.put("rscript", Path.of(rscript).toAbsolutePath().normalize().toString());
        request.put("r_libraries", libraries);
        Path spec = dir.resolve("request.json"), fit = dir.resolve("inference");
        Deseq2Contracts.json(spec, request);
        var diagnostics = new ByteArrayOutputStream();
        int status;
        try (var log = new PrintStream(diagnostics, true, StandardCharsets.UTF_8)) {
            status = Deseq2InferenceCli.run(new String[]{"--request", spec.toString()}, log, log);
        }
        if (status != 0) {
            Path state = fit.resolve("analysis-status.json");
            String detail = Files.isRegularFile(state)
                    ? String.valueOf(Deseq2Contracts.read(state).get("error")) : diagnostics.toString(StandardCharsets.UTF_8).strip();
            if (status == 3) throw new VariantScoreAnalysis.Unavailable(detail
                    + ". Supply permitted private R 4.6.1 and DESeq2 1.52.0 libraries or skip count inference");
            throw new IOException("Check DESeq2 inputs or model. " + detail);
        }
        input.check();
        samples.check();
        if (factors != null) factors.check();
        warnings.add("This analysis assumes preselected gene bodies, independent replicates and test versus control. "
                + "Both cutoffs use the same adjusted P values with filtering alpha 0.10. "
                + "Check inference/WARNINGS.md and inference/worker/stderr.log for DESeq2 details.");
        try (var table = open(fit.resolve("size-factors.tsv"), "sample", "size_factor");
             var nf = output(dir, "nf.tsv", "sample", "size_factor", "normalization_multiplier")) {
            for (var row : table) {
                double d = number(field(row, "size_factor"), "size_factor");
                if (d <= 0 || !Double.isFinite(1 / d)) throw new IOException("Invalid normalization factor");
                nf.printRecord(field(row, "sample"), d, 1 / d);
            }
        }
        int n = 0, main = 0, extended = 0, missing = 0;
        try (var table = open(fit.resolve("results/gb.tsv"), "gene", "log2FoldChange", "padj");
             var gb = output(dir, "gb_change.tsv", "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue",
                     "padj", "figure5", "extended7")) {
            for (var row : table) {
                Change c = change(row);
                gb.printRecord(field(row, "gene"), field(row, "baseMean"), field(row, "log2FoldChange"),
                        field(row, "lfcSE"), field(row, "stat"), field(row, "pvalue"), field(row, "padj"),
                        c.call(MAIN), c.call(EXTENDED));
                n++;
                if (c.p < MAIN) main++;
                if (c.p < EXTENDED) extended++;
                if (Double.isNaN(c.p)) missing++;
            }
        }
        manifest.put("genes", n);
        manifest.put("figure5_hits", main);
        manifest.put("extended7_hits", extended);
        manifest.put("unavailable_padj", missing);
        if (missing > 0) warnings.add(missing + " genes have unavailable adjusted P. Review original tests and filtering.");
    }

    record Change(double p, double lfc) {
        String call(double threshold) {
            if (Double.isNaN(p)) return "NA";
            if (p >= threshold) return "no";
            return lfc > 0 ? "increase" : "decrease";
        }
    }

    private static Change change(CSVRecord row) throws IOException {
        String adj = field(row, "padj"), log = field(row, "log2FoldChange");
        double p = adj.equals("NA") ? Double.NaN : number(adj, "padj");
        double lfc = log.equals("NA") ? Double.NaN : number(log, "log2FoldChange");
        if (p < 0 || p > 1 || (!Double.isNaN(p) && Double.isNaN(lfc)) || (p < EXTENDED && lfc == 0))
            throw new IOException("Expected a probability and compatible signed log2FoldChange at row " + row.getRecordNumber());
        return new Change(p, lfc);
    }

    private static void firstChange(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                    List<String> warnings) throws Exception {
        var genes = new LinkedHashMap<String,Change[]>();
        for (int i = 0; i < HOURS.length; i++) {
            String key = "hour" + HOURS[i];
            Pin pin = input(opts, key);
            manifest.put(key + "_sha256", pin.sha256());
            int seen = 0;
            try (var table = open(pin.path(), "gene", "log2FoldChange", "padj")) {
                for (var row : table) {
                    String gene = field(row, "gene");
                    if (i == 0) genes.putIfAbsent(gene, new Change[HOURS.length]);
                    Change[] series = genes.get(gene);
                    if (series == null) throw new IOException("Unmatched gene in --" + key);
                    if (series[i] != null) throw new IOException("Duplicate gene in --" + key);
                    series[i] = change(row);
                    seen++;
                }
            }
            if (seen == 0 || seen != genes.size()) throw new IOException("Require matching nonempty gene sets in all three files");
            pin.check();
        }
        int[] up = new int[HOURS.length], down = new int[HOURS.length], gaps = new int[HOURS.length];
        int uncertain = 0, hits = 0, incomplete = 0;
        try (var rows = output(dir, "first_change.tsv", "gene", "first_detected_hour", "direction",
                "unavailable_before_or_through_end", "call_1h", "call_4h", "call_12h")) {
            for (var entry : genes.entrySet()) {
                Change[] series = entry.getValue();
                int i = 0;
                boolean gap = false;
                while (i < HOURS.length && !(series[i].p < EXTENDED)) {
                    if (Double.isNaN(series[i].p)) gap = true;
                    i++;
                }
                boolean detected = i < HOURS.length;
                if (detected) {
                    if (series[i].lfc > 0) up[i]++;
                    else down[i]++;
                    hits++;
                    if (gap) gaps[i]++;
                } else if (gap) incomplete++;
                if (gap) uncertain++;
                rows.printRecord(entry.getKey(), detected ? HOURS[i] : "NA",
                        detected ? series[i].call(EXTENDED) : gap ? "unresolved" : "none", gap,
                        series[0].call(EXTENDED), series[1].call(EXTENDED), series[2].call(EXTENDED));
            }
        }
        try (var summary = output(dir, "timing.tsv", "hour", "first_detected", "increase", "decrease",
                "earlier_unavailable", "fraction_of_detections", "fraction_increase", "fraction_decrease")) {
            for (int i = 0; i < HOURS.length; i++) {
                int n = up[i] + down[i];
                summary.printRecord(HOURS[i], n, up[i], down[i], gaps[i],
                        hits == 0 ? "NA" : n / (double) hits, n == 0 ? "NA" : up[i] / (double) n,
                        n == 0 ? "NA" : down[i] / (double) n);
            }
        }
        manifest.put("genes", genes.size());
        manifest.put("detected", hits);
        manifest.put("no_hit_complete", genes.size() - hits - incomplete);
        manifest.put("no_hit_incomplete", incomplete);
        warnings.add("Check that these contrasts share the same control, effect orientation and gene universe. "
                + "First detection uses the first observed adjusted P below 0.10. This is a descriptive summary.");
        if (uncertain > 0) warnings.add(uncertain + " rows lack adjusted P before first detection or through the end. "
                + "Inspect flagged rows before interpreting timing. Earlier gaps do not exclude observed detections.");
    }
}
