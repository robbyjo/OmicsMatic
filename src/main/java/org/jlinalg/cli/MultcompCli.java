/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Joint inference using the caller's original R multcomp installation. */
final class MultcompCli {
    private MultcompCli() {}

    static final String HELP = """
            multcomp dunnett-original --input DATA.tsv[.gz] --response COLUMN --group COLUMN --control LEVEL --out NEW
              Fit a one-way model and compare each observed group to the specified control.
            multcomp glht-original --coefficients COEF.tsv --covariance COV.tsv --contrasts K.tsv --out NEW [--df 0]
              Supply term,estimate; row,column,covariance; and contrast,term,weight as TSV headers.
              Test the contrasts together with two-sided single-step adjustment and simultaneous intervals.
            Both commands accept --rscript PATH --expected-version VERSION --confidence 0.95 --seed 1 --timeout SECONDS.
            Install R packages multcomp and jsonlite in the selected library. Exit 3 reports an unavailable runtime.
            """;
    private static final Set<String> COMMON = Set.of("out", "rscript", "expected-version", "confidence", "seed", "timeout");
    private static final List<String> COLUMNS = List.of("contrast", "estimate", "std_error", "statistic", "p_value", "lower", "upper");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = new HashSet<>(COMMON);
            switch (args[0]) {
                case "dunnett-original" -> options.addAll(List.of("input", "response", "group", "control"));
                case "glht-original" -> options.addAll(List.of("coefficients", "covariance", "contrasts", "df"));
                default -> throw new IllegalArgumentException("Unknown multcomp operation " + args[0]);
            }
            var parsed = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), options);
            String operation = args[0].replace("-original", "");
            return VariantScoreAnalysis.execute("multcomp", args[0], parsed, out, err,
                    (dir, manifest, warnings) -> execute(operation, parsed, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See multcomp --help.");
            return 2;
        }
    }

    private static void execute(String operation, Map<String,String> opts, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        Map<String,Object> request = new LinkedHashMap<>();
        request.put("operation", operation);
        double confidence = FollowupSupport.number(opts, "confidence", .95);
        if (confidence <= 0 || confidence >= 1) throw new IOException("Supply --confidence strictly between 0 and 1");
        request.put("confidence", confidence);
        request.put("seed", FollowupSupport.integer(opts, "seed", 1, -Integer.MAX_VALUE, Integer.MAX_VALUE));
        if (opts.containsKey("expected-version")) {
            String version = FollowupSupport.required(opts, "expected-version");
            if (!version.matches("[0-9]+(?:[.-][0-9]+)+")) throw new IOException("Supply a numeric multcomp release for --expected-version");
            request.put("expected_version", version);
        }
        Map<String,List<String>> inputs = new LinkedHashMap<>();
        if (operation.equals("dunnett")) {
            String response = FollowupSupport.required(opts, "response");
            String group = FollowupSupport.required(opts, "group");
            if (response.equals(group)) throw new IOException("Select separate --response and --group columns");
            request.put("response", response);
            request.put("group", group);
            request.put("control", FollowupSupport.required(opts, "control"));
            inputs.put("input", List.of(response, group));
        } else {
            request.put("df", FollowupSupport.integer(opts, "df", 0, 0, Integer.MAX_VALUE));
            inputs.put("coefficients", List.of("term", "estimate"));
            inputs.put("covariance", List.of("row", "column", "covariance"));
            inputs.put("contrasts", List.of("contrast", "term", "weight"));
        }
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (var input : inputs.entrySet()) {
            String name = input.getKey();
            var pin = AnalysisFileSupport.input(opts, name);
            try (var table = AnalysisFileSupport.open(pin.path(), input.getValue().toArray(String[]::new))) {
                if (!table.iterator().hasNext()) throw new IOException("Provide at least one data row for --" + name);
            }
            pins.put(name, pin);
            hashes.put(name, pin.sha256());
            request.put(name, pin.path().toString());
        }
        request.put("input_sha256", hashes);
        manifest.put("input_sha256", hashes);
        int timeout = FollowupSupport.integer(opts, "timeout", 3600, 1, 604800);
        String runner = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        Path worker = dir.resolve("original.R"), config = dir.resolve("request.json"), log = dir.resolve("original.log");
        try {
            try (var stream = MultcompCli.class.getResourceAsStream("/org/jlinalg/multcomp/glht.R")) {
                if (stream == null) throw new IOException("Restore the complete JAR containing the multcomp R worker");
                Files.copy(stream, worker);
            }
            Files.writeString(config, new Gson().toJson(request));
            int rc = AnalysisFileSupport.process(List.of(runner, "--vanilla", worker.toAbsolutePath().toString(),
                    config.toAbsolutePath().toString(), dir.toAbsolutePath().toString()), log, dir, timeout);
            if (rc == 3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if (rc != 0) throw new IOException("R multcomp exited " + rc + ". " + AnalysisFileSupport.diagnostic(log));
            for (var pin : pins.values()) pin.check();
            verify(dir, operation, hashes, manifest, warnings);
        } finally {
            Files.deleteIfExists(config);
            Files.deleteIfExists(worker);
        }
    }

    private static void verify(Path dir, String operation, Map<String,String> hashes,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        try (var reader = Files.newBufferedReader(dir.resolve("runtime.json"));
             var table = AnalysisFileSupport.open(dir.resolve("comparisons.tsv"), COLUMNS.toArray(String[]::new))) {
            var runtime = JsonParser.parseReader(reader).getAsJsonObject();
            if (!runtime.get("operation").getAsString().equals(operation)
                    || !runtime.get("input_sha256").equals(new Gson().toJsonTree(hashes)))
                throw new IOException("Original multcomp result has a different operation or input digest");
            if (!table.getHeaderNames().equals(COLUMNS)) throw new IOException("Invalid original comparison table headers");
            var names = new HashSet<String>();
            for (var row : table) {
                String name = AnalysisFileSupport.field(row, "contrast");
                if (!names.add(name)) throw new IOException("Duplicate comparison in original output: " + name);
                double estimate = AnalysisFileSupport.number(row.get("estimate"), "estimate");
                double se = AnalysisFileSupport.number(row.get("std_error"), "std_error");
                AnalysisFileSupport.number(row.get("statistic"), "statistic");
                double p = AnalysisFileSupport.number(row.get("p_value"), "p_value");
                double low = AnalysisFileSupport.number(row.get("lower"), "lower");
                double high = AnalysisFileSupport.number(row.get("upper"), "upper");
                if (se <= 0 || p < 0 || p > 1 || low > estimate || high < estimate)
                    throw new IOException("Invalid original multcomp estimates or interval for " + name);
            }
            if (names.isEmpty() || names.size() != runtime.get("n_contrasts").getAsInt())
                throw new IOException("Incomplete original multcomp comparison family");
            manifest.put("n_contrasts", names.size());
            manifest.put("multcomp_version", runtime.get("multcomp_version").getAsString());
            for (var message : runtime.getAsJsonArray("warnings")) warnings.add(message.getAsString());
        }
    }
}
