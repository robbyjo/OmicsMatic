/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

final class MastOriginal {
    private MastOriginal() {}

    static final Set<String> OPTIONS = Set.of("assay", "cells", "covariates", "factors",
            "reference-levels", "test", "test-type", "scale", "detection-rate", "method",
            "ebayes", "rscript", "expected-version", "timeout", "out");
    static final String HELP = """
            mast fit-original --assay GENES_BY_CELLS.tsv[.gz] --cells METADATA.tsv[.gz]
              --covariates group,age --factors group --reference-levels group=control
              --test groupcase --out NEW [--test-type coefficient|term]
              [--scale log|counts --detection-rate none|fraction|scaled --method bayesglm|glm --ebayes true|false]
              [--rscript PATH --expected-version VERSION --timeout SECONDS]
              log accepts a prepared, zero-preserving assay. counts computes log2(1+raw count).
              Metadata cell IDs must exactly match the assay columns. Supply fixed effects as named columns.
            """;

    private static List<String> names(String csv, String option) throws IOException {
        if (csv.isEmpty()) return List.of();
        var values = Arrays.stream(csv.split(",", -1)).map(String::strip).toList();
        if (values.stream().anyMatch(s -> s.isEmpty() || s.chars().anyMatch(Character::isISOControl))
                || values.stream().distinct().count() != values.size())
            throw new IOException("Supply distinct, nonblank column names for --" + option);
        return values;
    }

    private static String choice(Map<String,String> opts, String key, String... choices) throws IOException {
        String value = opts.getOrDefault(key, choices[0]);
        if (!List.of(choices).contains(value))
            throw new IOException("--" + key + " accepts " + String.join(" or ", choices));
        return value;
    }

    static Map<String,Object> request(Map<String,String> opts) throws IOException {
        var q = new LinkedHashMap<String,Object>();
        var numericAndFactors = names(FollowupSupport.required(opts, "covariates"), "covariates");
        var factors = names(opts.getOrDefault("factors", ""), "factors");
        if (numericAndFactors.isEmpty() || !numericAndFactors.containsAll(factors))
            throw new IOException("Supply covariates and include every --factors name in --covariates");
        var references = new LinkedHashMap<String,String>();
        if (opts.containsKey("reference-levels")) {
            for (String entry : opts.get("reference-levels").split(",", -1)) {
                int eq = entry.indexOf('=');
                if (eq < 1 || eq + 1 == entry.length())
                    throw new IOException("Use --reference-levels FACTOR=LEVEL[,FACTOR=LEVEL]");
                String key = entry.substring(0, eq).strip(), level = entry.substring(eq + 1);
                if (!factors.contains(key) || references.putIfAbsent(key, level) != null)
                    throw new IOException("Each reference level must name a distinct declared factor: " + key);
            }
        }
        q.put("covariates", numericAndFactors);
        q.put("factors", factors);
        q.put("references", references);
        q.put("test", FollowupSupport.required(opts, "test"));
        q.put("test_type", choice(opts, "test-type", "coefficient", "term"));
        q.put("scale", choice(opts, "scale", "log", "counts"));
        q.put("detection_rate", choice(opts, "detection-rate", "none", "fraction", "scaled"));
        q.put("method", choice(opts, "method", "bayesglm", "glm"));
        q.put("ebayes", FollowupSupport.bool(opts, "ebayes", true));
        if (opts.containsKey("expected-version")) {
            String version = opts.get("expected-version");
            if (!version.matches("[0-9]+([.][0-9]+)+"))
                throw new IOException("Use a numeric MAST package version, for example 1.21.3");
            q.put("expected_version", version);
        }
        return q;
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var q = request(opts);
        Path assay = Path.of(FollowupSupport.required(opts, "assay")).toAbsolutePath().normalize();
        Path cells = Path.of(FollowupSupport.required(opts, "cells")).toAbsolutePath().normalize();
        var assayPin = Impute5Original.Pin.read(assay);
        var cellsPin = Impute5Original.Pin.read(cells);
        q.put("assay", assay.toString());
        q.put("cells", cells.toString());
        q.put("assay_sha256", assayPin.sha256());
        q.put("cells_sha256", cellsPin.sha256());
        executeWorker("fit.R", q, opts, out);
        assayPin.check();
        cellsPin.check();
        try (var reader = Files.newBufferedReader(out.resolve("runtime.json"))) {
            var info = JsonParser.parseReader(reader).getAsJsonObject();
            int genes = info.get("genes").getAsInt(), n = info.get("cells").getAsInt();
            int coefficients = info.get("coefficients").getAsInt();
            if (genes < 1 || n < 2 || coefficients < 2 || !info.get("assay_sha256").getAsString().equals(assayPin.sha256())
                    || !info.get("cells_sha256").getAsString().equals(cellsPin.sha256()))
                throw new IOException("MAST result has inconsistent input dimensions or digests");
            verify(out.resolve("design.tsv"), List.of("coefficient", "term", "reference", "tested"), coefficients);
            verify(out.resolve("hurdle.tsv"), List.of("gene", "component", "df", "chisq", "p_value", "p_adjust_bh"), 3L * genes);
            verify(out.resolve("coefficients.tsv"), List.of("gene", "component", "coefficient", "estimate", "std_error"), 2L * genes * coefficients);
            manifest.put("mast_version", info.get("mast_version").getAsString());
            manifest.put("cells", n);
            manifest.put("genes", genes);
            for (var warning : info.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        }
    }

    static void executeWorker(String resource, Map<String,Object> q, Map<String,String> opts, Path out) throws Exception {
        int timeout = FollowupSupport.integer(opts, "timeout", 7200, 1, 604800);
        String exe = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        Path worker = out.resolve("worker.R"), request = out.resolve("request.json"), log = out.resolve("original.log");
        try {
            try (var source = MastOriginal.class.getResourceAsStream("/org/jlinalg/mast/" + resource)) {
                if (source == null) throw new IOException("Restore the complete JAR containing the MAST worker");
                Files.copy(source, worker);
            }
            Files.writeString(request, new Gson().toJson(q));
            int rc = Impute5Original.process(List.of(exe, "--vanilla", worker.toAbsolutePath().toString(),
                    request.toAbsolutePath().toString(), out.toAbsolutePath().toString()), log, out, timeout);
            if (rc == 3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (rc != 0) throw new IOException("Original MAST failed. " + Impute5Original.diagnostic(log));
        } finally {
            Files.deleteIfExists(request);
            Files.deleteIfExists(worker);
        }
    }

    private static void verify(Path file, List<String> header, long expected) throws IOException {
        try (var reader = Files.newBufferedReader(file);
             var parser = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var rows = parser.iterator();
            if (!rows.hasNext() || !rows.next().toList().equals(header))
                throw new IOException("Unexpected MAST result header in " + file.getFileName());
            long count = 0;
            while (rows.hasNext()) {
                if (rows.next().size() != header.size()) throw new IOException("Malformed MAST result row in " + file.getFileName());
                count++;
            }
            if (count != expected) throw new IOException("Incomplete MAST result in " + file.getFileName());
        }
    }
}
