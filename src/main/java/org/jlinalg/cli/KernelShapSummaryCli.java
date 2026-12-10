/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Mean absolute SHAP with signed within-person group sums as used by P191. */
final class KernelShapSummaryCli {
    private KernelShapSummaryCli() {}

    static final String HELP = """
        kernelshap summarize --values shap.tsv [--feature-groups FILE] [--strata FILE] --out NEW
        Values require TSV columns sample, output, feature and shap. Each output needs the same
        features for every explained sample. Optional mappings have TSV headers "feature<TAB>group"
        and "sample<TAB>stratum". A feature map selects features and assigns each to one group.
        Within each sample, add the signed SHAP values in each group before taking the absolute
        value. Report the mean and descending rank per output and stratum in importance.tsv.
        This groups existing explanations. To use a different background, rerun the explaining model.
        """;

    private record Observation(String output, String sample) {}
    private record Population(String output, String stratum) {}
    private record Row(String featureGroup, int samples, double mean) {}
    private static final Comparator<Observation> OBSERVATIONS =
            Comparator.comparing(Observation::output).thenComparing(Observation::sample);
    private static final Comparator<Population> POPULATIONS =
            Comparator.comparing(Population::output).thenComparing(Population::stratum);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var flags = FollowupSupport.options(args, Set.of("values","feature-groups","strata","out"));
            return VariantScoreAnalysis.execute("kernelshap", "summarize", flags, out, err,
                    (work, manifest, warnings) -> summarize(flags, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See kernelshap summarize --help.");
            return 2;
        }
    }

    @FunctionalInterface
    private interface ReadRow { void accept(String[] fields) throws IOException; }

    private static void readTable(Path path, List<String> required, ReadRow consumer) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String first = in.readLine();
            if (first == null) throw new IOException("Empty table " + path);
            List<String> header = List.of(first.split("\t", -1));
            if (new HashSet<>(header).size() != header.size() || !header.containsAll(required))
                throw new IOException("Expected distinct TSV column names including " + required + " in " + path);
            int[] indices = required.stream().mapToInt(header::indexOf).toArray();
            int row = 1;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != header.size()) throw new IOException("Wrong column count at " + path + " row " + row);
                String[] selected = new String[indices.length];
                for (int i = 0; i < indices.length; i++) {
                    selected[i] = fields[indices[i]];
                    if (selected[i].isBlank()) throw new IOException("Empty " + required.get(i) + " at " + path + " row " + row);
                }
                consumer.accept(selected);
            }
        }
    }

    private static Map<String,String> mapping(Path path, String key, String value) throws IOException {
        if (path == null) return null;
        var result = new HashMap<String,String>();
        readTable(path, List.of(key,value), fields -> {
            if (result.putIfAbsent(fields[0], fields[1]) != null)
                throw new IOException("Duplicate " + key + " in mapping: " + fields[0]);
        });
        if (result.isEmpty()) throw new IOException("Empty " + key + " mapping in " + path);
        return result;
    }

    private static class SignedSum {
        private double sum, correction;
        private int exponent = Double.MIN_EXPONENT - 1;

        void add(double number) {
            // A shared power-of-two scale keeps large partial sums finite before cancellation or averaging.
            int nextExponent = Math.getExponent(number);
            if (nextExponent > exponent) {
                sum = Math.scalb(sum, exponent - nextExponent);
                correction = Math.scalb(correction, exponent - nextExponent);
                exponent = nextExponent;
            }
            double scaled = Math.scalb(number, -exponent);
            double next = sum + scaled;
            correction += Math.abs(sum) >= Math.abs(scaled) ? (sum - next) + scaled : (scaled - next) + sum;
            sum = next;
        }

        double dividedBy(int divisor) throws IOException {
            double result = Math.scalb((sum + correction) / divisor, exponent);
            if (!Double.isFinite(result)) throw new IOException("Grouped SHAP contributions exceed finite numeric range");
            return result;
        }
    }

    private static class Mean {
        private final SignedSum sum = new SignedSum();
        private int samples;
        void add(double signed) {
            sum.add(Math.abs(signed));
            samples++;
        }
    }

    private static void summarize(Map<String,String> options, Path work, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        FollowupSupport.required(options,"values");
        var paths = new LinkedHashMap<String,Path>();
        var hashes = new LinkedHashMap<String,String>();
        for (var key : List.of("values","strata","feature-groups")) {
            if (options.containsKey(key)) {
                Path file = Path.of(options.get(key));
                paths.put(key,file);
                hashes.put(key, FollowupSupport.hash(file));
            }
        }
        var strata = mapping(paths.get("strata"),"sample","stratum");
        var groups = mapping(paths.get("feature-groups"),"feature","group");
        var values = new TreeMap<Observation,Map<String,Double>>(OBSERVATIONS);
        readTable(paths.get("values"), List.of("sample","output","feature","shap"), fields -> {
            var obs = new Observation(fields[1],fields[0]);
            double value;
            try {
                value = Double.parseDouble(fields[3]);
            } catch (NumberFormatException ex) {
                throw new IOException("Invalid SHAP contribution for " + obs.sample() + " / " + fields[2], ex);
            }
            if (!Double.isFinite(value)) throw new IOException("Nonfinite SHAP contribution for " + obs.sample() + " / " + fields[2]);
            var features = values.computeIfAbsent(obs, unused -> new TreeMap<>());
            if (features.putIfAbsent(fields[2],value) != null)
                throw new IOException("Duplicate sample/output/feature: " + obs.sample() + " / " + obs.output() + " / " + fields[2]);
        });
        if (values.isEmpty()) throw new IOException("Supply at least one explained sample");
        var layouts = new HashMap<String,Set<String>>();
        var summaries = new TreeMap<Population,Map<String,Mean>>(POPULATIONS);
        var inputFeatures = new HashSet<String>();
        var seenSamples = new HashSet<String>();
        for (var entry : values.entrySet()) {
            var obs = entry.getKey();
            var features = entry.getValue();
            var expected = layouts.putIfAbsent(obs.output(), features.keySet());
            if (expected != null && !expected.equals(features.keySet()))
                throw new IOException("Incomplete feature set at sample " + obs.sample() + ", output " + obs.output() + ". Supply every feature for each sample");
            inputFeatures.addAll(features.keySet());
            seenSamples.add(obs.sample());
            String stratum = strata == null ? "ALL" : strata.get(obs.sample());
            if (stratum == null) throw new IOException("No stratum supplied for sample " + obs.sample());
            var perSample = new TreeMap<String,SignedSum>();
            for (var item : features.entrySet()) {
                String group = groups == null ? item.getKey() : groups.get(item.getKey());
                if (group != null) perSample.computeIfAbsent(group, unused -> new SignedSum()).add(item.getValue());
            }
            if (perSample.isEmpty()) throw new IOException("No mapped features in output " + obs.output());
            var means = summaries.computeIfAbsent(new Population(obs.output(),stratum), unused -> new TreeMap<>());
            for (var item : perSample.entrySet())
                means.computeIfAbsent(item.getKey(), unused -> new Mean()).add(item.getValue().dividedBy(1));
        }
        if (groups != null) {
            for (String name : groups.keySet())
                if (!inputFeatures.contains(name)) throw new IOException("Mapped feature absent from values: " + name);
            if (inputFeatures.size() != groups.size())
                warnings.add((inputFeatures.size()-groups.size()) + " distinct input features were omitted by the supplied feature-group map. Check that the selection matches your analysis.");
        }
        if (strata != null && strata.size() > seenSamples.size())
            warnings.add((strata.size()-seenSamples.size()) + " stratum assignments refer to samples absent from the supplied SHAP values.");
        writeRows(work, summaries);
        for (var file : paths.entrySet())
            if (!hashes.get(file.getKey()).equals(FollowupSupport.hash(file.getValue())))
                throw new IOException("Input changed while summarizing: " + file.getValue());
        manifest.put("input_sha256",hashes);
        manifest.put("samples",seenSamples.size());
        manifest.put("outputs",layouts.size());
        manifest.put("sample_output_pairs",values.size());
        manifest.put("input_features",inputFeatures.size());
        manifest.put("within_sample_signed_sum_before_absolute_value",true);
    }

    private static void writeRows(Path work, Map<Population,Map<String,Mean>> summaries) throws IOException {
        try (var table = VariantScoreAnalysis.output(work, "importance.tsv", "stratum","output","feature_group","samples","mean_abs_shap","rank")) {
            for (var pop : summaries.entrySet()) {
                var rows = new ArrayList<Row>();
                for (var entry : pop.getValue().entrySet()) {
                    var mean = entry.getValue();
                    rows.add(new Row(entry.getKey(), mean.samples, mean.sum.dividedBy(mean.samples)));
                }
                rows.sort(Comparator.comparingDouble(Row::mean).reversed().thenComparing(Row::featureGroup));
                int rank = 0;
                for (int i = 0; i < rows.size(); i++) {
                    Row row = rows.get(i);
                    if (i == 0 || row.mean() != rows.get(i-1).mean()) rank = i+1;
                    table.printRecord(pop.getKey().stratum(),pop.getKey().output(),row.featureGroup(),row.samples(),row.mean(),rank);
                }
            }
        }
    }
}
