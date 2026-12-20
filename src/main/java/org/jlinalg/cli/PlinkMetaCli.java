/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;

/** Mapped, two-allele PLINK 1.9 inverse-variance meta-analysis. */
final class PlinkMetaCli {
    private PlinkMetaCli() {}

    static final String HELP = """
            plink-meta --manifest STUDIES.tsv --profile 1.90b6.21|1.9.0|1.9.2 --out NEW
              [--layout p072|plink] [--effect qt|or|logscale] [--study true|false]
              [--report-all true|false] [--chunk-rows 250000]
            Supply at least two independent studies in a TSV with columns study and file.
            Relative paths resolve beside the manifest. Use one assembly, numeric autosomes,
            positive positions and SE, and consistent strands. Whitespace or gzip (.gz).
            p072 (default) uses CHROMOSOME POSITION MARKERNAME EA NEA BETA SE.
            plink uses CHR BP SNP A1 A2 BETA SE. Effects refer to EA or A1.
            qt (default) pools BETA directly. or reads OR with log-scale SE. logscale
            reads log odds BETA and SE. Both odds modes report OR and log-scale SE.
            1.90b6.21 (P072) and 1.9.0 match IDs alone. Check position conflicts.
            1.9.2 matches chromosome, position and ID. No strand inference or liftover.
            Default output requires two usable studies. report-all includes singletons.
            study adds aligned F0, F1, ... in manifest order. Both switches default false.
            Read meta.tsv, issues.tsv and manifest.yaml. Review WARNINGS.md if present.
            SKIP3. Restore missing files. FAIL2. Correct inputs and retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("-h")
                || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("manifest", "out", "profile",
                    "layout", "effect", "study", "report-all", "chunk-rows"));
            return VariantScoreAnalysis.execute("plink-meta", "pool", options, out, err, (dir, manifest, warnings) -> {
                String profile = FollowupSupport.required(options, "profile");
                String layout = options.getOrDefault("layout", "p072");
                String effect = options.getOrDefault("effect", "qt");
                if (!Set.of("1.90b6.21", "1.9.0", "1.9.2").contains(profile))
                    throw new IllegalArgumentException("Choose --profile 1.90b6.21, 1.9.0 or 1.9.2");
                if (!Set.of("p072", "plink").contains(layout))
                    throw new IllegalArgumentException("Choose --layout p072 or plink");
                if (!Set.of("qt", "logscale", "or").contains(effect))
                    throw new IllegalArgumentException("Choose --effect qt, logscale or or");
                boolean mapped = profile.equals("1.9.2");
                boolean study = FollowupSupport.bool(options, "study", false);
                boolean all = FollowupSupport.bool(options, "report-all", false);
                boolean odds = !effect.equals("qt");
                int chunk = FollowupSupport.integer(options, "chunk-rows", 250000, 1, 1000000);
                manifest.put("plink_profile", profile);
                manifest.put("variant_key", mapped ? "CHR BP SNP" : "SNP");
                manifest.put("effect_mode", effect);
                manifest.put("input_layout", layout);
                manifest.put("report_all", all);
                manifest.put("study_columns", study);
                if (!mapped) warnings.add("WARNING. Historical PLINK matches IDs alone. Check the build and "
                        + "inspect POSITION_CONFLICT in issues.tsv before using pooled estimates.");
                var source = AnalysisFileSupport.input(options, "manifest");
                manifest.put("study_manifest_sha256", source.sha256());
                var studies = PlinkMetaInputs.read(source);
                var header = new ArrayList<>(List.of("CHR", "BP", "SNP", "A1", "A2", "N", "P", "P(R)",
                        odds ? "OR" : "BETA", odds ? "OR(R)" : "BETA(R)", "Q", "I"));
                if (study) for (int i = 0; i < studies.size(); i++) header.add("F" + i);
                header.addAll(List.of("SE", "SE(R)", "Z", "Z(R)", "Q_STAT", "TAU2"));
                try (var sort = new PlinkMetaSort(dir, chunk, mapped);
                     var results = VariantScoreAnalysis.output(dir, "meta.tsv", header.toArray(String[]::new));
                     var issues = VariantScoreAnalysis.output(dir, "issues.tsv", "study", "line", "SNP", "CHR", "BP", "reason")) {
                    for (int i = 0; i < studies.size(); i++) {
                        var input = studies.get(i);
                        long count = input.load(sort, i, layout, effect);
                        manifest.put("F" + i, java.util.Map.of("study", input.name(), "file", input.pin().path().toString(),
                                "sha256", input.pin().sha256(), "rows", count));
                    }
                    var pool = new PlinkMetaPool(studies, profile, odds, all, study, results, issues);
                    sort.finish(pool::accept);
                    pool.finish(manifest, warnings);
                }
                for (var input : studies) input.pin().check();
                source.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See plink-meta --help.");
            return 2;
        }
    }
}
