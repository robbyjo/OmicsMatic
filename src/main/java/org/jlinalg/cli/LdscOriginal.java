/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class LdscOriginal {
    private LdscOriginal() {}
    static final Set<String> OPTIONS = Set.of("sumstats", "sumstats2", "ref-ld", "ref-ld-chr", "w-ld",
            "w-ld-chr", "intercept-h2", "intercept-gencov", "no-intercept", "samp-prev", "pop-prev",
            "n-blocks", "two-step", "chisq-max", "m", "not-m-5-50", "return-silly-things",
            "ldsc", "python", "expected-version", "timeout", "out");
    static final String HELP = """
            ldsc-tools h2-original --sumstats TRAIT.sumstats.gz --ldsc PATH/ldsc.py --python PATH
              --ref-ld-chr PREFIX --w-ld-chr PREFIX --out NEW [--expected-version 1.0.1]
            ldsc-tools rg-original uses the same inputs plus --sumstats2 OTHER.sumstats.gz.
              Supply original munge_sumstats files with SNP, Z, N and, for rg, A1 and A2.
              Whole-file prefixes: --ref-ld, --w-ld. Chromosome prefixes accept @ or append 1..22.
              Optional: --n-blocks N --no-intercept true|false --intercept-h2 VALUES
              --intercept-gencov DUMMY,VALUE (rg only) --samp-prev VALUES --pop-prev VALUES
              --two-step CUTOFF --chisq-max MAX --m COUNTS --not-m-5-50 true|false
              --return-silly-things true|false (rg only) --timeout SECONDS.
            """;

    private static String prefix(Map<String,String> opts, String name, boolean multiple) throws IOException {
        String[] entries = FollowupSupport.required(opts, name).split(",", -1);
        if (!multiple && entries.length != 1) throw new IOException("Supply one LD-score regression weight prefix");
        var result = new ArrayList<String>();
        for (String s : entries) {
            if (s.isBlank()) throw new IOException("Empty LD-score prefix for --" + name);
            String p = Path.of(s).toAbsolutePath().normalize().toString();
            if ((s.endsWith("/") || s.endsWith(File.separator)) && !p.endsWith(File.separator)) p += File.separator;
            result.add(p);
        }
        return String.join(",", result);
    }

    private static List<String> vector(String value, String key, int count, boolean prevalence) throws IOException {
        var entries = new ArrayList<String>();
        for (String item : value.split(",", -1)) {
            if (prevalence && count == 2 && item.equalsIgnoreCase("nan")) { entries.add("nan"); continue; }
            double x;
            try { x = Double.parseDouble(item); }
            catch (NumberFormatException e) { throw new IOException("Supply numeric values for --" + key); }
            if (!Double.isFinite(x) || (prevalence && !(x > 0 && x < 1)) || (key.equals("m") && x <= 0))
                throw new IOException("Value outside the permitted range for --" + key);
            entries.add(Double.toString(x));
        }
        if (count > 0 && entries.size() != count) throw new IOException("Supply " + count + " value(s) for --" + key);
        return entries;
    }

    static Map<String,Object> request(String operation, Map<String,String> opts) throws IOException {
        boolean rg = operation.equals("rg-original");
        if (!rg && !operation.equals("h2-original")) throw new IOException("Choose h2-original or rg-original");
        if (rg != opts.containsKey("sumstats2")) throw new IOException("Supply --sumstats2 only for rg-original");
        if (!rg && (opts.containsKey("intercept-gencov") || opts.containsKey("return-silly-things")))
            throw new IOException("Covariance intercepts and out-of-bounds correlations are rg-original options");
        if (opts.containsKey("samp-prev") != opts.containsKey("pop-prev"))
            throw new IOException("Supply both sample and population prevalence for liability-scale output");
        var q = new LinkedHashMap<String,Object>();
        q.put("operation", operation);
        for (String base : List.of("ref-ld", "w-ld")) {
            boolean chr = opts.containsKey(base + "-chr");
            if (chr == opts.containsKey(base)) throw new IOException("Supply exactly one of --" + base + " and --" + base + "-chr");
            String key = chr ? base + "-chr" : base;
            q.put(key, prefix(opts, key, base.equals("ref-ld")));
        }
        int count = rg ? 2 : 1;
        for (String key : List.of("samp-prev", "pop-prev", "intercept-h2", "intercept-gencov", "m"))
            if (opts.containsKey(key)) q.put(key, String.join(",", vector(opts.get(key), key,
                    key.equals("m") ? -1 : count, key.endsWith("-prev"))));
        if (q.containsKey("samp-prev")) {
            String[] sample = q.get("samp-prev").toString().split(","), pop = q.get("pop-prev").toString().split(",");
            for (int i = 0; i < count; i++) if (sample[i].equals("nan") != pop[i].equals("nan"))
                throw new IOException("For a quantitative trait, both prevalence entries must be nan");
        }
        q.put("n-blocks", FollowupSupport.integer(opts, "n-blocks", 200, 2, Integer.MAX_VALUE));
        for (String key : List.of("no-intercept", "not-m-5-50", "return-silly-things"))
            if (FollowupSupport.bool(opts, key, false)) q.put(key, true);
        if (q.containsKey("no-intercept") && (q.containsKey("intercept-h2") || q.containsKey("intercept-gencov")))
            throw new IOException("Choose --no-intercept or explicit intercept values");
        for (String key : List.of("two-step", "chisq-max")) if (opts.containsKey(key)) {
            String x = vector(opts.get(key), key, 1, false).get(0);
            if (Double.parseDouble(x) <= 0) throw new IOException("Supply a positive --" + key);
            q.put(key, x);
        }
        if (q.containsKey("two-step") && (q.containsKey("no-intercept") || q.containsKey("intercept-h2") || q.containsKey("intercept-gencov")))
            throw new IOException("The two-step estimator requires unconstrained intercepts");
        q.put("expected-version", opts.getOrDefault("expected-version", "1.0.1"));
        return q;
    }

    static void run(String operation, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var q = request(operation, opts);
        if (!opts.containsKey("ldsc")) throw new VariantScoreAnalysis.Unavailable(
                "Restore bulik/ldsc, supply --ldsc /path/to/ldsc.py and --python for its compatible environment");
        var pins = new ArrayList<Impute5Original.Pin>();
        for (String key : List.of("ldsc", "sumstats", "sumstats2")) {
            if (key.equals("sumstats2") && !operation.equals("rg-original")) continue;
            Path p = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
            if (!key.equals("ldsc") && operation.equals("rg-original") && p.toString().contains(","))
                throw new IOException("Use comma-free paths for the original --rg comma-separated input pair");
            var pin = Impute5Original.Pin.read(p); pins.add(pin);
            q.put(key, p.toString()); q.put(key + "_sha256", pin.sha256());
        }
        int timeout = FollowupSupport.integer(opts, "timeout", 7200, 1, 604800);
        Path worker = out.resolve("worker.py"), request = out.resolve("request.json"), log = out.resolve("original.log");
        try {
            try (var stream = LdscOriginal.class.getResourceAsStream("/org/jlinalg/ldsc/original.py")) {
                if (stream == null) throw new IOException("Restore the packaged LDSC worker in the OmicsMatic JAR");
                Files.copy(stream, worker);
            }
            Files.writeString(request, new Gson().toJson(q));
            int rc = Impute5Original.process(List.of(FollowupSupport.executable(opts.getOrDefault("python", "python2")),
                    "-B", worker.toAbsolutePath().toString(), request.toAbsolutePath().toString(), out.toAbsolutePath().toString()), log, out, timeout);
            if (rc == 3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (rc != 0) throw new IOException("Original LDSC failed. " + Impute5Original.diagnostic(log));
        } finally { Files.deleteIfExists(request); Files.deleteIfExists(worker); }
        for (var pin : pins) pin.check();
        try (var reader = Files.newBufferedReader(out.resolve("runtime.json"))) {
            var info = JsonParser.parseReader(reader).getAsJsonObject();
            if (!info.get("operation").getAsString().equals(operation)
                    || !info.get("version").getAsString().equals(q.get("expected-version"))
                    || !info.get("sumstats_sha256").getAsString().equals(q.get("sumstats_sha256")))
                throw new IOException("Original LDSC returned inconsistent input or version provenance");
            boolean rg = operation.equals("rg-original");
            if (rg && !info.get("sumstats2_sha256").getAsString().equals(q.get("sumstats2_sha256")))
                throw new IOException("Original LDSC returned inconsistent second trait provenance");
            if (Files.readAllLines(out.resolve("heritability.tsv")).size() != (rg ? 3 : 2)
                    || (rg && Files.readAllLines(out.resolve("rg.tsv")).size() != 2)
                    || Files.size(out.resolve("ldsc.log")) == 0 || Files.size(out.resolve("reference-inputs.json")) == 0)
                throw new IOException("Original LDSC returned incomplete regression tables or reference provenance");
            manifest.put("ldsc_version", info.get("version").getAsString());
            for (var warning : info.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        }
    }
}
