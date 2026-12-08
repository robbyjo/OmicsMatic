/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Deterministic composition predictions from expanded sccomp posterior coefficients. */
final class SccompPredict {
    private SccompPredict() {}

    private record Draw(String chain, String draw) {}
    private record Design(List<String> terms, Map<String,double[]> samples) {}
    private record Posterior(Map<Draw,Map<String,double[]>> draws, Set<String> groups) {}

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        Design design = readDesign(ExpansionHunterCli.input(options, "design", manifest));
        Posterior posterior = readPosterior(ExpansionHunterCli.input(options, "coefficients", manifest),
                design.terms(), warnings);
        Map<String,double[]> observed = options.containsKey("observed")
                ? readObserved(ExpansionHunterCli.input(options, "observed", manifest), design, posterior) : Map.of();
        String writeDraws = options.getOrDefault("draw-output", "false");
        if (!writeDraws.equals("true") && !writeDraws.equals("false"))
            throw new IOException("--draw-output expects true or false");
        write(design, posterior, observed, Boolean.parseBoolean(writeDraws), work, warnings);
        manifest.put("samples", design.samples().size());
        manifest.put("cell_groups", posterior.groups().size());
        manifest.put("posterior_draws", posterior.draws().size());
        manifest.put("design_parameters", design.terms());
    }

    private static String key(String value, String field) throws IOException {
        if (value.isBlank()) throw new IOException("Blank " + field + " identifier");
        return value;
    }

    private static Design readDesign(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            List<String> header = ExpansionHunterCli.header(reader.readLine(), "sample");
            if (!header.get(0).equals("sample") || header.size() < 2)
                throw new IOException("The design must begin with sample followed by fitted parameter names");
            List<String> terms = List.copyOf(header.subList(1, header.size()));
            for (String term : terms) key(term, "parameter");
            var samples = new LinkedHashMap<String,double[]>();
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cells = line.split("\t", -1);
                if (cells.length != header.size()) throw new IOException("Incorrect column count in the design");
                double[] x = new double[terms.size()];
                for (int j = 0; j < x.length; j++) x[j] = NumbatTable.numeric(cells[j + 1], terms.get(j), false);
                if (samples.putIfAbsent(key(cells[0], "sample"), x) != null)
                    throw new IOException("Duplicate design sample " + cells[0]);
            }
            if (samples.isEmpty()) throw new IOException("The design has no samples");
            return new Design(terms, samples);
        }
    }

    private static Posterior readPosterior(Path path, List<String> terms, List<String> warnings) throws IOException {
        var draws = new LinkedHashMap<Draw,Map<String,double[]>>();
        var groups = new LinkedHashSet<String>();
        var unused = new LinkedHashSet<String>();
        var index = index(terms);
        long estimatedBytes = 0;
        Boolean chainLabelsPresent = null;
        try (var table = new NumbatTable(path, "draw", "parameter", "cell_group")) {
            boolean longFormat = table.has("component") && table.has("value");
            if (!longFormat) table.require("beta");
            CSVRecord row;
            while ((row = table.next()) != null) {
                if (longFormat && !row.get("component").equals("composition")) continue;
                String term = key(row.get("parameter"), "parameter");
                Integer column = index.get(term);
                if (column == null) {
                    unused.add(term);
                    continue;
                }
                String group = key(row.get("cell_group"), "cell_group");
                groups.add(group);
                String chain = table.has("chain") ? row.get("chain") : "";
                boolean labeled = !chain.isEmpty();
                if (labeled && chain.isBlank()) throw new IOException("Whitespace-only chain identifier");
                if (chainLabelsPresent != null && chainLabelsPresent != labeled)
                    throw new IOException("Mixed blank and explicit chain identifiers. Supply the original chain IDs throughout, or use globally unique draw IDs throughout");
                chainLabelsPresent = labeled;
                Draw id = new Draw(chain, key(row.get("draw"), "draw"));
                var block = draws.computeIfAbsent(id, ignored -> new LinkedHashMap<>());
                double[] beta = block.get(group);
                if (beta == null) {
                    // Allow headroom for labels, hash tables, and the per-sample probability matrix.
                    estimatedBytes += 256L + 16L * terms.size() + 2L * group.length();
                    if (estimatedBytes > Runtime.getRuntime().maxMemory() / 3)
                        throw new IOException("Posterior exceeds the working heap. Allocate a larger Java heap or supply a smaller set of complete draws");
                    beta = new double[terms.size()];
                    Arrays.fill(beta, Double.NaN);
                    block.put(group, beta);
                }
                if (!Double.isNaN(beta[column]))
                    throw new IOException("Duplicate coefficient for chain/draw " + id + ", " + group + ", " + term);
                beta[column] = NumbatTable.numeric(row.get(longFormat ? "value" : "beta"), "composition coefficient", false);
            }
        }
        if (draws.isEmpty() || groups.size() < 2)
            throw new IOException("Supply complete composition coefficients for every design term and at least two cell groups");
        for (var entry : draws.entrySet()) {
            if (entry.getValue().size() != groups.size())
                throw new IOException("Missing cell group(s) for " + entry.getKey());
            for (var b : entry.getValue().entrySet())
                for (int j = 0; j < terms.size(); j++)
                    if (Double.isNaN(b.getValue()[j]))
                        throw new IOException("Missing coefficient " + terms.get(j) + " in " + entry.getKey() + " for " + b.getKey());
        }
        if (Boolean.FALSE.equals(chainLabelsPresent)) warnings.add("Chain labels were unavailable. Source draw IDs are used in one unlabelled namespace; supply original chain IDs when iteration numbers repeat across chains.");
        if (!unused.isEmpty()) warnings.add("The design omits fitted composition terms " + unused
                + ". This prediction uses the supplied subdesign. Include all fitted terms to reproduce the full model.");
        return new Posterior(draws, groups);
    }

    private static Map<String,Integer> index(Collection<String> values) {
        Map<String,Integer> index = new LinkedHashMap<>();
        for (String value : values) index.put(value, index.size());
        return index;
    }

    private static Map<String,double[]> readObserved(Path path, Design design, Posterior posterior) throws IOException {
        var observed = new LinkedHashMap<String,double[]>();
        var groups = index(posterior.groups());
        try (var table = new NumbatTable(path, "sample", "cell_group", "count")) {
            CSVRecord row;
            while ((row = table.next()) != null) {
                String sample = row.get("sample");
                Integer group = groups.get(row.get("cell_group"));
                if (!design.samples().containsKey(sample) || group == null)
                    throw new IOException("Observed sample or cell group is absent from the prediction: " + sample + ", " + row.get("cell_group"));
                var values = observed.computeIfAbsent(sample, ignored -> {
                    double[] a = new double[groups.size()];
                    Arrays.fill(a, Double.NaN);
                    return a;
                });
                if (!Double.isNaN(values[group])) throw new IOException("Duplicate observed sample/cell group: " + sample + ", " + row.get("cell_group"));
                values[group] = NumbatTable.numeric(row.get("count"), "observed count or proportion", false);
                if (values[group] < 0) throw new IOException("Observed counts or proportions must be nonnegative");
            }
        }
        for (String sample : design.samples().keySet()) {
            double[] counts = observed.get(sample);
            if (counts == null || Arrays.stream(counts).anyMatch(Double::isNaN))
                throw new IOException("Missing observed groups for " + sample + ". Include explicit zeroes for measured zero counts");
            if (!Double.isFinite(Arrays.stream(counts).sum()))
                throw new IOException("Observed exposure exceeds the finite range at " + sample);
        }
        return observed;
    }

    private static void write(Design design, Posterior posterior, Map<String,double[]> observed,
                              boolean includeDraws, Path work, List<String> warnings) throws IOException {
        var groups = List.copyOf(posterior.groups());
        int zeroExposure = 0;
        try (var summaries = VariantScoreAnalysis.output(work, "predictions.tsv", "sample", "cell_group",
                        "proportion_mean", "proportion_lower", "proportion_upper");
             var individual = includeDraws ? VariantScoreAnalysis.output(work, "prediction-draws.tsv",
                        "sample", "cell_group", "chain", "draw", "proportion") : null;
             var residuals = observed.isEmpty() ? null : VariantScoreAnalysis.output(work, "residuals.tsv",
                        "sample", "cell_group", "residuals", "exposure")) {
            double[][] probs = new double[groups.size()][posterior.draws().size()];
            double[] logits = new double[groups.size()];
            for (var sample : design.samples().entrySet()) {
                int k = 0;
                for (var draw : posterior.draws().entrySet()) {
                    for (int i = 0; i < groups.size(); i++) {
                        double[] beta = draw.getValue().get(groups.get(i));
                        double value = 0;
                        for (int j = 0; j < beta.length; j++) value += beta[j] * sample.getValue()[j];
                        if (!Double.isFinite(value)) throw new IOException("Nonfinite linear predictor for " + sample.getKey());
                        logits[i] = value;
                    }
                    double max = Arrays.stream(logits).max().orElseThrow();
                    double denom = 0;
                    for (int i = 0; i < logits.length; i++) {
                        logits[i] = Math.exp(logits[i] - max);
                        denom += logits[i];
                    }
                    for (int i = 0; i < logits.length; i++) {
                        probs[i][k] = logits[i] / denom;
                        if (individual != null) individual.printRecord(sample.getKey(), groups.get(i),
                                draw.getKey().chain(), draw.getKey().draw(), probs[i][k]);
                    }
                    k++;
                }
                double[] counts = observed.get(sample.getKey());
                double exposure = counts == null ? 0 : Arrays.stream(counts).sum();
                if (counts != null && exposure == 0) zeroExposure++;
                for (int i = 0; i < groups.size(); i++) {
                    double[] p = probs[i];
                    double mean = Arrays.stream(p).average().orElseThrow();
                    Arrays.sort(p);
                    summaries.printRecord(sample.getKey(), groups.get(i), mean, quantile(p, 0.025), quantile(p, 0.975));
                    if (residuals != null)
                        residuals.printRecord(sample.getKey(), groups.get(i), counts[i] / exposure - mean, exposure);
                }
            }
        }
        if (zeroExposure > 0) warnings.add(zeroExposure + " observed sample(s) had zero total exposure. Their residuals are NaN in the source arithmetic.");
    }

    private static double quantile(double[] sorted, double p) {
        double position = (sorted.length - 1) * p;
        int lo = (int) Math.floor(position);
        int hi = (int) Math.ceil(position);
        double fraction = position - lo;
        return (1 - fraction) * sorted[lo] + fraction * sorted[hi];
    }
}
