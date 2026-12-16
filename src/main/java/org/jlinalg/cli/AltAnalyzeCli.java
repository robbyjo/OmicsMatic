/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R006. Both operations start from processed numeric tables. */
final class AltAnalyzeCli {
    private AltAnalyzeCli() {}

    private static final String HELP = """
            altanalyze markers --expression LOG2.tsv --groups GROUPS.tsv --out NEW
              LOG2 starts with gene and symbol, then one column per sample. GROUPS needs sample and group.
              Supply normalized log2 values. Select up to --top 60 markers per group.
              Report up to --pcs 3 right singular vectors (0 skips PCA). --zscore true|false (default true).
            altanalyze project --reference REF.tsv --query QUERY.tsv --profile study|altanalyze3 --seed 42 --out NEW
              REF columns are cell, group, x, y. QUERY needs cell and group (previously assigned).
              Set --jitter 0.05 for the maximum offset on either axis. Seed must be nonnegative.
              study samples one cell. altanalyze3 follows the later open implementation including dense groups.
              Visualization only. Neither profile reproduces the unavailable historical random draws.
            SKIP3. Restore missing inputs. FAIL2. Fix data or settings and retry with a new --out.
            See docs/literature/altanalyze.md for exact scope and interpretation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean markers = args[0].equals("markers");
            var allowed = switch (args[0]) {
                case "markers" -> Set.of("expression", "groups", "top", "pcs", "zscore", "out");
                case "project" -> Set.of("reference", "query", "profile", "seed", "jitter", "out");
                default -> throw new IllegalArgumentException("Choose markers or project");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("altanalyze", args[0], options, out, err, (dir, manifest, warnings) -> {
                var a = pin(options, manifest, markers ? "expression" : "reference");
                var b = pin(options, manifest, markers ? "groups" : "query");
                if (markers) AltAnalyzeMarkers.run(options, a.path(), b.path(), dir, manifest, warnings);
                else AltAnalyzeProjection.run(options, a.path(), b.path(), dir, manifest, warnings);
                a.check();
                b.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See altanalyze --help.");
            return 2;
        }
    }

    private static Pin pin(Map<String,String> options, Map<String,Object> manifest, String key) throws IOException {
        var file = input(options, key);
        manifest.put(key + "_sha256", file.sha256());
        return file;
    }

    static String id(CSVRecord r, String key) throws IOException {
        String value = field(r, key);
        if (!value.strip().equals(value) || value.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Remove surrounding spaces and control characters from " + key + " at record " + r.getRecordNumber());
        return value;
    }
}
