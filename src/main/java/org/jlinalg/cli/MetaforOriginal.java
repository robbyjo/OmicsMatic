/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Calls the operator's installed metafor package with a typed rma.uni request. */
final class MetaforOriginal {
    private MetaforOriginal() {}

    static final Set<String> OPTIONS = Set.of("input", "out", "effect", "se", "variance",
            "method", "test", "weights", "moderators", "factors", "reference-levels", "intercept",
            "study", "confidence", "na-action", "heterogeneity-ci", "rscript", "expected-version", "timeout");
    static final String HELP = """
            metafor fit-original --input EFFECTS.tsv[.gz] --out NEW [--effect yi --variance vi | --se COL]
              [--method REML|FE|EE|DL|ML|PM --test z|t|knha --confidence .95 --heterogeneity-ci true|false]
              [--moderators x,y --factors group --reference-levels group=control --intercept true|false]
              [--weights COLUMN --study LABEL_COLUMN --na-action omit|fail --expected-version 4.6-0 --rscript PATH --timeout SECONDS]
              Reads one row per independent study effect; writes coefficients.tsv, model.tsv and weights.tsv.
            """;

    private static String choice(Map<String,String> opts, String key, String... values) throws IOException {
        String selected = opts.getOrDefault(key, values[0]);
        if (!List.of(values).contains(selected)) throw new IOException("Choose --" + key + " " + String.join("|", values));
        return selected;
    }

    static Map<String,Object> request(Map<String,String> opts) throws IOException {
        if (opts.containsKey("se") && opts.containsKey("variance"))
            throw new IOException("Choose one sampling uncertainty column, --se or --variance.");
        var q = new LinkedHashMap<String,Object>();
        q.put("effect", opts.containsKey("effect") ? FollowupSupport.required(opts, "effect") : "yi");
        String uncertainty = opts.containsKey("se") ? "se" : "variance";
        q.put(uncertainty, opts.containsKey(uncertainty) ? FollowupSupport.required(opts, uncertainty) : "vi");
        if (q.get("effect").equals(q.get(uncertainty))) throw new IOException("Use distinct effect and uncertainty columns.");
        q.put("method", choice(opts, "method", "REML","FE","EE","DL","ML","PM"));
        boolean heterogeneityCi = FollowupSupport.bool(opts,"heterogeneity-ci",false);
        if (heterogeneityCi && List.of("FE","EE").contains(q.get("method")))
            throw new IOException("Q-profile heterogeneity intervals require a random-effects method (REML, ML, DL, or PM).");
        q.put("heterogeneity_ci", heterogeneityCi);
        q.put("test", choice(opts, "test", "z","t","knha"));
        q.put("na_action", choice(opts,"na-action","omit","fail"));
        double level;
        try { level = Double.parseDouble(opts.getOrDefault("confidence", ".95")); }
        catch (NumberFormatException e) { throw new IOException("Supply a fractional confidence between 0 and 1."); }
        if (!(level > 0 && level < 1)) throw new IOException("Supply a fractional confidence between 0 and 1.");
        q.put("confidence", level);
        var mods = RStatsOriginal.names(opts.getOrDefault("moderators", ""));
        var factors = RStatsOriginal.names(opts.getOrDefault("factors", ""));
        if (mods.stream().anyMatch(factors::contains)) throw new IOException("Use distinct numeric moderators and categorical factors.");
        var refs = new LinkedHashMap<String,String>();
        if (opts.containsKey("reference-levels")) {
            for (String item : opts.get("reference-levels").split(",", -1)) {
                String[] pair = item.split("=", 2);
                if (pair.length != 2 || !factors.contains(pair[0]) || pair[1].isEmpty() ||
                        refs.putIfAbsent(pair[0], pair[1]) != null)
                    throw new IOException("Use --reference-levels FACTOR=LEVEL for distinct declared factors.");
            }
        }
        boolean intercept = FollowupSupport.bool(opts,"intercept",true);
        if (mods.isEmpty() && factors.isEmpty() && !intercept) throw new IOException("Supply at least one moderator without an intercept.");
        q.put("moderators", mods); q.put("factors", factors); q.put("references", refs); q.put("intercept",intercept);
        for (String key : List.of("weights","study","expected-version"))
            if (opts.containsKey(key)) q.put(key, FollowupSupport.required(opts,key));
        return q;
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Map<String,Object> q = request(opts);
        Path input = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        var pin = Impute5Original.Pin.read(input);
        q.put("input", input.toString()); q.put("input_sha256", pin.sha256());
        Path worker = out.resolve("worker.R"), request = out.resolve("request.json"), log = out.resolve("original.log");
        try {
            try (var resource = MetaforOriginal.class.getResourceAsStream("/org/jlinalg/metafor/fit.R")) {
                if (resource == null) throw new IOException("Restore the package containing the original metafor worker.");
                Files.copy(resource, worker);
            }
            Files.writeString(request, new Gson().toJson(q));
            int exit = Impute5Original.process(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                    "--vanilla", worker.toAbsolutePath().toString(), request.toAbsolutePath().toString(), out.toAbsolutePath().toString()),
                    log, out, FollowupSupport.integer(opts,"timeout",3600,1,604800));
            if (exit == 3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (exit != 0) throw new IOException("Original metafor failed. " + Impute5Original.diagnostic(log));
        } finally {
            Files.deleteIfExists(worker);
            Files.deleteIfExists(request);
        }
        pin.check();
        try (var reader = Files.newBufferedReader(out.resolve("runtime.json"))) {
            var info = JsonParser.parseReader(reader).getAsJsonObject();
            int k = info.get("k").getAsInt(), p = info.get("p").getAsInt();
            if (k < 1 || p < 1 || !pin.sha256().equals(info.get("input_sha256").getAsString()))
                throw new IOException("Inconsistent metafor input identity or model dimensions.");
            for (var table : Map.of("coefficients.tsv", p, "model.tsv", 1, "weights.tsv", k).entrySet()) {
                try (var rows = Files.lines(out.resolve(table.getKey()))) {
                    if (rows.count() != 1L + table.getValue()) throw new IOException("Incomplete metafor output in " + table.getKey());
                }
            }
            if (Boolean.TRUE.equals(q.get("heterogeneity_ci"))) {
                try (var rows = Files.lines(out.resolve("heterogeneity-ci.tsv"))) {
                    if (rows.count() != 5) throw new IOException("Incomplete original Q-profile heterogeneity intervals.");
                }
            }
            manifest.put("metafor_version", info.get("metafor_version").getAsString());
            for (var warning : info.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        }
    }
}
