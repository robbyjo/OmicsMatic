/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native operations consuming the upstream chromosome vectors and interval files. */
final class HaprohPostCli {
    private HaprohPostCli() {}
    static final String HELP = """
              haproh segments --posterior FILE --map FILE --positions FILE --iid ID --chrom CHR --out NEW
                Read one non-ROH probability, genetic coordinate (Morgans) and GRCh37 position per marker.
                Options: --cutoff-post 0.999 --min-initial-cm 2 --min-final-cm 4 --max-gap-cm 0.5
                         --min-short-cm 2 --min-long-cm 4 --extend-snps 0
              haproh summarize --manifest TSV --out NEW [--cutoffs-cm 4,8,12,20 --min-snps-per-cm 100]
                Manifest columns: iid, pop, path (source roh.csv or individual roh_full.csv); optional covered_snps.
                Give files in chromosome order, including an actual header-only file for a zero-call sample.
                Optional --max-gap-cm 0.5 --min-short-cm 2 --min-long-cm 4 control source cohort merging.
                --plot true writes observed/expected length-class PDFs with source cousin and panmictic models.
                Outputs include individual cumulative counts and lengths, exclusive length classes and population means.
              haproh population-size --manifest TSV --out NEW [--min-cm 4 --max-cm 20]
                Fit the hapROH likelihood over 1,000 values of 2Ne from 100 to 100,000.
                Options: --min-2ne 100 --max-2ne 100000 --grid-points 1000 --likelihood-drop 1.92
                Uses lengths from every listed individual, including samples with zero observed ROH.
            """;

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        try {
            Set<String> allowed = new HashSet<>();
            if (operation.equals("segments")) {
                allowed.addAll(List.of("posterior", "map", "positions", "iid", "chrom", "out"));
                allowed.addAll(HaprohSegments.OPTIONS);
            } else if (operation.equals("summarize")) {
                allowed.addAll(List.of("manifest", "out", "cutoffs-cm", "min-snps-per-cm", "plot",
                        "max-gap-cm", "min-short-cm", "min-long-cm"));
            } else if (operation.equals("population-size")) {
                allowed.addAll(List.of("manifest","out","min-cm","max-cm","min-2ne","max-2ne","grid-points","likelihood-drop"));
            } else {
                throw new IllegalArgumentException("Unknown hapROH operation " + operation);
            }
            Map<String,String> options = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("hapROH", operation, options, out, err, (dir, manifest, warnings) -> {
                if (operation.equals("segments")) {
                    Path probabilities = input(options, "posterior"), map = input(options, "map"), pos = input(options, "positions");
                    var calls = HaprohSegments.call(doubles(probabilities), doubles(map), positions(pos),
                            FollowupSupport.required(options, "iid"), FollowupSupport.required(options, "chrom"),
                            HaprohSegments.settings(options));
                    HaprohSegments.write(dir.resolve("roh.csv"), calls);
                    manifest.put("input_sha256", Map.of("posterior", FollowupSupport.hash(probabilities),
                            "map", FollowupSupport.hash(map), "positions", FollowupSupport.hash(pos)));
                    manifest.put("called_blocks", calls.blocks().size());
                } else if (operation.equals("population-size")) {
                    HaprohPopulationSize.run(options, dir, manifest, warnings);
                } else {
                    HaprohCohort.run(options, dir, manifest);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See haproh --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> options, String key) {
        return Path.of(FollowupSupport.required(options, key));
    }

    private static double[] doubles(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            return reader.lines().filter(line -> !line.isBlank()).mapToDouble(line -> Double.parseDouble(line.strip())).toArray();
        }
    }

    private static long[] positions(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            return reader.lines().filter(line -> !line.isBlank()).mapToLong(line -> Long.parseLong(line.strip())).toArray();
        }
    }
}
