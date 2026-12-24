/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.meta.GwamaMath;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Stream prepared cohort estimates through the GWAMA 2.2.2 marker equations. */
final class GwamaNative {
    private GwamaNative() {}

    static final String HELP = """
            gwama-native --input FILE.tsv[.gz] --scale beta|log-or|or --model fixed|random|both|p074 --out NEW
              [--ldsc true] [--output-lambda VALUE] [--study-qc true] [--sorted true]
              Supply trait, marker, cohort, ea, nea and beta, se. For odds ratios use or, lower95.
              Optional stratum separates analyses. Keep each trait/stratum/marker together.
              Use independent estimates on the same strand. Only exact allele swaps are aligned.
              --sorted true requires increasing trait, stratum and marker text in that order.
              --ldsc true requires ldsc_intercept for each unadjusted SE.
              --output-lambda changes the association P value only when above one.
              p074 requires ldsc_intercept, group maf and lead_q (NA for a nonlead).
              Supply prefiltered cohorts or add --study-qc true with imputation_quality and mac.
              p074 applies the fixed fit and retains eligible random-effects sensitivity fits.
              Check results.tsv, contributions.tsv, decisions.tsv and WARNINGS.md.
              Missing input skips analysis (3). Invalid data fail the batch (2). Retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(args, Set.of("input", "scale", "model", "ldsc",
                    "output-lambda", "study-qc", "sorted", "out"));
            return VariantScoreAnalysis.execute("gwama-native", "pool", opt, out, err,
                    (dir, manifest, warnings) -> analyze(opt, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check gwama-native --help and retry in a new directory.");
            return 2;
        }
    }

    record Settings(String scale, String model, boolean ldsc, double lambda, boolean studyQc, boolean sorted) {
        boolean p074() { return model.equals("p074"); }

        static Settings read(Map<String,String> opt) throws IOException {
            String scale = FollowupSupport.required(opt, "scale");
            String model = FollowupSupport.required(opt, "model");
            if (!Set.of("beta","log-or","or").contains(scale))
                throw new IOException("Choose --scale beta, log-or, or the odds-ratio scale (or)");
            if (!Set.of("fixed","random","both","p074").contains(model))
                throw new IOException("Choose --model fixed, random, both or p074");
            boolean profile = model.equals("p074");
            boolean ldsc = flag(opt, "ldsc", profile), qc = flag(opt, "study-qc", false);
            double lambda = number(opt.getOrDefault("output-lambda","1"), "--output-lambda");
            if (lambda <= 0) throw new IOException("Supply a positive --output-lambda");
            if (qc && !profile) throw new IOException("--study-qc true requires --model p074");
            if (profile && (!ldsc || lambda != 1))
                throw new IOException("P074 requires unadjusted SEs and study LDSC intercepts, without output correction");
            return new Settings(scale, model, ldsc, lambda, qc, flag(opt, "sorted", false));
        }

        List<String> columns() {
            var names = new ArrayList<>(List.of("trait","marker","cohort","ea","nea"));
            names.addAll(scale.equals("or") ? List.of("or","lower95") : List.of("beta","se"));
            if (ldsc) names.add("ldsc_intercept");
            if (p074()) names.addAll(List.of("maf","lead_q"));
            if (studyQc) names.addAll(List.of("imputation_quality","mac"));
            return names;
        }
    }

    static String label(CSVRecord r, String field) throws IOException {
        String s = field(r, field);
        if (s.equals("NA") || s.equals(".") || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + field + " at row " + r.getRecordNumber());
        return s;
    }

    record Key(String trait, String stratum, String marker) implements Comparable<Key> {
        static Key read(CSVRecord r) throws IOException {
            return new Key(label(r,"trait"), r.isMapped("stratum") ? label(r,"stratum") : ".",
                    label(r,"marker"));
        }
        @Override public int compareTo(Key other) {
            int v = trait.compareTo(other.trait);
            if (v == 0) v = stratum.compareTo(other.stratum);
            return v == 0 ? marker.compareTo(other.marker) : v;
        }
    }

    private static void analyze(Map<String,String> opt, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Settings settings = Settings.read(opt);
        var pin = input(opt, "input");
        var pool = new GwamaPool(settings);
        Set<Key> seen = settings.sorted ? null : new HashSet<>();
        try (var table = IntogenTables.open(pin.path(), settings.columns());
             var results = output(dir, "results.tsv", "trait","marker","stratum","ea","nea","model","studies",
                     "beta","se","lower95_beta","upper95_beta","z","p","neg_log10_p","q","q_p","i2","tau2",
                     "or","or_se","lower95_or","upper95_or","p_underflow","or_overflow","palindromic",
                     "normal_p","normal_neg_log10_p","chi2_neg_log10_q_p");
             var decisions = output(dir, "decisions.tsv", "trait","marker","stratum","input_rows","studies",
                     "maf","lead_q","retained","sensitivity","reason");
             var audit = output(dir, "contributions.tsv", "trait","marker","stratum","cohort","ea","nea","beta","se",
                     "ldsc_intercept","swapped","aligned_beta","adjusted_se","study_qc","imputation_quality","mac",
                     "fixed_weight","random_weight")) {
            if (!settings.ldsc && table.getHeaderNames().contains("ldsc_intercept") && !opt.containsKey("ldsc"))
                throw new IOException("Found ldsc_intercept. Use --ldsc true to adjust SEs or --ldsc false to ignore it");
            if (settings.p074() && !settings.studyQc && !opt.containsKey("study-qc")
                    && (table.getHeaderNames().contains("mac") || table.getHeaderNames().contains("imputation_quality")))
                throw new IOException("Use --study-qc true to filter by quality and MAC or --study-qc false for prefiltered data");
            Key previous = null;
            for (CSVRecord row : table) {
                Key key = Key.read(row);
                if (!key.equals(previous)) {
                    if (previous != null) pool.finish(previous, results, decisions, audit);
                    if (settings.sorted ? previous != null && previous.compareTo(key) >= 0 : !seen.add(key))
                        throw new IOException("Keep each group together and check sort order at " + key);
                    previous = key;
                }
                pool.add(key, row);
            }
            if (previous == null) throw new IOException("Supply at least one cohort estimate");
            pool.finish(previous, results, decisions, audit);
        }
        pin.check();
        manifest.put("input_sha256", pin.sha256());
        manifest.put("gwama_source_sha256", GwamaMath.ORIGINAL_SOURCE_SHA256);
        manifest.put("model", settings.model);
        manifest.put("scale", settings.scale);
        manifest.put("output_lambda", settings.lambda);
        manifest.put("ldsc_adjustment", settings.ldsc);
        manifest.put("study_qc", settings.studyQc);
        pool.report(manifest, warnings);
    }
}
