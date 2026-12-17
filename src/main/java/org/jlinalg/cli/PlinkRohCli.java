/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Command and output contract for the native PLINK 1.9 ROH scan. */
final class PlinkRohCli {
    private PlinkRohCli() {}
    static final Set<String> ALLOWED = Set.of("task", "bfile", "options-file", "out", "maf",
            "homozyg-snp", "homozyg-kb", "homozyg-density", "homozyg-gap", "homozyg-het",
            "homozyg-window-snp", "homozyg-window-het", "homozyg-window-missing", "homozyg-window-threshold");
    static final String HELP = """
            plink-tools --task roh --bfile BED_PREFIX --out NEW [--maf 0.05]
              [--homozyg-snp 100] [--homozyg-kb 1000] [--homozyg-density 50]
              [--homozyg-gap 1000] [--homozyg-het MAX] [--homozyg-window-snp 50]
              [--homozyg-window-het 1] [--homozyg-window-missing 5] [--homozyg-window-threshold 0.05]
            Native Java scan of all samples on sorted autosomes 1 through 22. Supply a variant-major
            BED, BIM and FAM. By default no frequency filter or per-run heterozygote cap is applied.
            Optional MAF uses called founders. Provide settings directly or via --options-file JSON.
            Review WARNINGS.md and analysis-status.json before using segments.tsv, markers.tsv and
            samples.tsv. SKIP3 restore the files. FAIL2 correct the input or options and retry in NEW.
            NO_RESULT means no qualifying runs. See docs/literature/plink-roh.md.
            """;

    private static int count(Map<String,String> opts, String key, int fallback, int min) {
        try {
            int value = Integer.parseInt(opts.getOrDefault(key, Integer.toString(fallback)));
            if (value >= min) return value;
        } catch (NumberFormatException ignored) { }
        throw new IllegalArgumentException("Set --" + key + " to an integer of at least " + min);
    }

    private static double value(Map<String,String> opts, String key, double fallback, double max) {
        if (!opts.containsKey(key)) return fallback;
        try {
            double d = Double.parseDouble(opts.get(key));
            if (d > 0 && d <= max) return d;
        } catch (NumberFormatException ignored) { }
        throw new IllegalArgumentException("Set --" + key + " above zero and at most " + max);
    }

    private static PlinkRohScan.Settings settings(Map<String,String> opts) {
        double gap = value(opts, "homozyg-gap", 1000, 2147483.645);
        double kb = value(opts, "homozyg-kb", 1000, 2147483.646);
        double density = value(opts, "homozyg-density", 50, 2147483.645);
        if (gap < 0.001) throw new IllegalArgumentException("Set --homozyg-gap to at least 0.001 kb");
        if (kb < 0x1.0p-44) throw new IllegalArgumentException("Increase --homozyg-kb");
        double epsilon = 0x1.0p-44;
        return new PlinkRohScan.Settings(
                count(opts, "homozyg-window-snp", 50, 2),
                count(opts, "homozyg-window-het", 1, 0),
                count(opts, "homozyg-window-missing", 5, 0),
                value(opts, "homozyg-window-threshold", 0.05, 1),
                count(opts, "homozyg-snp", 100, 2),
                1 + (int) (kb * 1000 * (1 - epsilon)),
                (int) (density * 1000 * (1 + epsilon)),
                (int) (gap * 1000 * (1 + epsilon)),
                count(opts, "homozyg-het", Integer.MAX_VALUE, 0),
                value(opts, "maf", 0, 0.5));
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream output, PrintStream error) throws Exception {
        var opts = parsed.options();
        PlinkToolsCli.validateOptions(opts, ALLOWED);
        var warnings = new ArrayList<String>();
        int[] code = {0};
        externalTransaction(opts, "plink-tools roh", (root, manifest) -> {
            Path staged = Files.createDirectory(root.resolve("tables"));
            long segments = 0;
            String status;
            try {
                var config = settings(opts);
                Path prefix = Path.of(required(opts, "bfile")).toAbsolutePath().normalize();
                var files = new ArrayList<AnalysisFileSupport.Pin>();
                for (String ext : List.of("fam", "bim", "bed")) {
                    var input = AnalysisFileSupport.Pin.read(Path.of(prefix + "." + ext));
                    files.add(input);
                    manifest.put(ext + "_sha256", input.sha256());
                }
                manifest.put("engine", "native-plink-1.9-roh");
                if (parsed.recipeSha256() != null) manifest.put("recipe_sha256", parsed.recipeSha256());
                manifest.put("settings", config.toString());
                if ((int) (config.threshold() + 1.0 - 0x1.0p-30) == 0)
                    warnings.add("The PLINK window threshold rounds down to zero required hits at some positions. "
                            + "Review --homozyg-window-threshold before interpreting runs.");
                var counts = PlinkRohScan.run(prefix, staged, config);
                for (var input : files) {
                    input.check();
                    if (!input.sha256().equals(hash(input.path()))) throw new IOException("BED-set input changed");
                }
                segments = counts.segments();
                manifest.put("retained_markers", counts.retained());
                manifest.put("maf_excluded_markers", counts.filtered());
                manifest.put("no_founder_calls", counts.noFounderCalls());
                if (counts.noFounderCalls() > 0)
                    warnings.add("PLINK retains " + counts.noFounderCalls() + " markers without called founders under --maf. Review missingness and FAM parent identifiers before interpreting runs.");
                if (counts.shortChromosomes() > 0)
                    warnings.add(counts.shortChromosomes() + " chromosomes had too few retained markers for one full window. Review marker coverage.");
                if (counts.partialTails() > 0)
                    warnings.add("Review " + counts.partialTails() + " short chromosomes. The PLINK 1.9 end rule can reduce eligibility near the last window.");
                status = segments == 0 ? "NO_RESULT" : "completed";
                if (segments == 0)
                    warnings.add(0, "NO_RESULT. No qualifying segments. Review retained markers, missingness, window size and run thresholds before interpreting zero counts.");
            } catch (IOException | IllegalArgumentException | ArithmeticException e) {
                boolean missing = e instanceof VariantScoreAnalysis.Unavailable
                        || e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                code[0] = missing ? 3 : 2;
                status = missing ? "skipped" : "failed";
                String message = Objects.toString(e.getMessage(), e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]", " ");
                warnings.add(0, (missing ? "SKIP3. Restore readable BED, BIM and FAM files. "
                        : "FAIL2. Correct the input or option. ") + message + ". Retry with a new output directory.");
            }
            if (code[0] == 0) {
                for (String file : List.of("segments.tsv", "markers.tsv", "samples.tsv"))
                    Files.move(staged.resolve(file), root.resolve(file));
            }
            removeTree(staged);
            manifest.put("analysis_status", status);
            manifest.put("segments", segments);
            Files.writeString(root.resolve("analysis-status.json"),
                    "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + ",\"segments\":" + segments + "}\n");
            Files.writeString(root.resolve("WARNINGS.md"), "# Runs of homozygosity — " + status
                    + "\n\n" + String.join("\n\n", warnings)
                    + "\n\nMEAN_KB is NA when NSEG is zero. Review the marker panel and thresholds before comparing samples.\n");
        });
        warnings.forEach(error::println);
        output.println("Review analysis-status.json and WARNINGS.md in " + opts.get("out"));
        return code[0];
    }
}
