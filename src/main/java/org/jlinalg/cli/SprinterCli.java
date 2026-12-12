/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.singlecell.SprinterCloneProliferation;

final class SprinterCli {
    private SprinterCli() {}

    private static final String HELP = """
            sprinter clone-proliferation --input ANNOTATIONS.tsv[.gz] --out NEW_DIR
              [--sample-column NAME] [--cell-column NAME] [--clone-column NAME] [--phase-column NAME]
            Summarize observed G1, S and G2 counts for each clone within each sample.
            The input needs one row per cell. SAMPLE and TUMOUR are recognized grouping columns.
            Files without a sample column are treated as a single sample. Use --sample-column
            for other grouping columns when clone identifiers repeat between samples.
            clone-proliferation.tsv includes S, G2 and S+G2 fractions among assigned, classified cells.
            Rows missing a clone or resolved phase are counted in manifest.yaml.
            sprinter run-original --help shows the inputs for inference with an eligible upstream installation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("run-original")) return SprinterOriginal.run(args, out, err);
        if (args.length == 0 || Arrays.stream(args).anyMatch(arg -> arg.equals("--help") || arg.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("clone-proliferation")) {
                throw new IllegalArgumentException("Choose clone-proliferation or run-original");
            }
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "sample-column", "cell-column", "clone-column", "phase-column"));
            return VariantScoreAnalysis.execute("sprinter", args[0], options, out, err,
                    (dir, manifest, warnings) -> summarize(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sprinter --help.");
            return 2;
        }
    }

    private static void summarize(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) {
            throw new VariantScoreAnalysis.Unavailable("Supply the per-cell annotation TSV for --input at " + input);
        }
        manifest.put("engine", "native-java");
        manifest.put("input_sha256", FollowupSupport.hash(input));
        var result = SprinterCloneProliferation.summarize(input, dir.resolve("clone-proliferation.tsv"),
                options.get("sample-column"), options.get("cell-column"), options.get("clone-column"),
                options.get("phase-column"));
        manifest.put("input_cells", result.inputCells());
        manifest.put("included_cells", result.includedCells());
        manifest.put("unassigned_cells", result.unassignedCells());
        manifest.put("unclassified_assigned_cells", result.unclassifiedCells());
        manifest.put("sample_clone_groups", result.groups());
        if (result.groups() == 0) {
            throw new VariantScoreAnalysis.Unavailable("No cell has both a clone assignment and a resolved G1, S or G2 phase. Check the clone and phase columns");
        }
        if (result.includedCells() < result.inputCells()) {
            warnings.add("Cells excluded for missing clone assignment: " + result.unassignedCells()
                    + ". Assigned cells excluded for unresolved phase: " + result.unclassifiedCells()
                    + ". Review the input annotations before interpreting the fractions.");
        }
    }
}
