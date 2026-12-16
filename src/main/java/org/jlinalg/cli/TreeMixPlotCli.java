/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class TreeMixPlotCli {
    static final String HELP = """
            treemix plot --stem FIT_PREFIX --out NEW [--panel both|tree|residuals] [--order POP_ORDER]
                         [--plot-script /path/to/plotting_funcs.R] [--rscript Rscript]
              Render original TreeMix 1.13 PDFs and export the plotted graph coordinates and residuals.
              The residual order defaults to the observed covariance header. An order file lists each
              population once and may include an R colour in a second column. R requires RColorBrewer.
              Set OMICSMATIC_TREEMIX_PLOT_SCRIPT to the plotting_funcs.R from the upstream archive.
            """;
    static final String SOURCE_SHA256 = "87987745503da50c8d794ac0cda1d1f553f9ce906dc6e447a5428c11605d4bcf";
    private static final Set<String> OPTIONS = Set.of("stem", "out", "panel", "order", "plot-script", "rscript");

    private TreeMixPlotCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String, String> options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("TreeMix", "plot", options, out, err,
                    (work, manifest, warnings) -> plot(options, work, manifest, warnings));
        } catch (IllegalArgumentException error) {
            err.println("FAIL2. " + error.getMessage() + ". See treemix plot --help.");
            return 2;
        }
    }

    private static Path requiredFile(String value, String instruction) throws IOException {
        Path path = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable(instruction + " at " + path);
        return path;
    }

    private static void plot(Map<String, String> options, Path work, Map<String, Object> manifest,
                             List<String> warnings) throws Exception {
        Path stem = Path.of(FollowupSupport.required(options, "stem")).toAbsolutePath().normalize();
        String panel = options.getOrDefault("panel", "both");
        if (!Set.of("both", "tree", "residuals").contains(panel))
            throw new IOException("Use --panel both, tree or residuals");
        if (panel.equals("tree") && options.containsKey("order"))
            throw new IOException("--order controls the residual heatmap. Choose --panel residuals or both");

        var suffixes = new ArrayList<>(List.of(".covse.gz"));
        if (!panel.equals("residuals")) suffixes.addAll(List.of(".vertices.gz", ".edges.gz"));
        if (!panel.equals("tree")) suffixes.addAll(List.of(".cov.gz", ".modelcov.gz"));
        var checksums = new LinkedHashMap<String, String>();
        for (String suffix : suffixes) {
            Path input = requiredFile(stem + suffix, "Restore the TreeMix fit output");
            checksums.put(suffix, FollowupSupport.hash(input));
        }
        Path order = null;
        if (options.containsKey("order")) {
            order = requiredFile(options.get("order"), "Restore the population order");
            checksums.put("population_order", FollowupSupport.hash(order));
        }
        manifest.put("fit_prefix", stem.toString());
        manifest.put("input_sha256", checksums);
        manifest.put("panel", panel);

        String sourcePath = options.getOrDefault("plot-script",
                System.getenv().getOrDefault("OMICSMATIC_TREEMIX_PLOT_SCRIPT", ""));
        if (sourcePath.isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --plot-script from the TreeMix 1.13 source archive");
        Path source = requiredFile(sourcePath, "Restore the original plotting_funcs.R");
        if (!SOURCE_SHA256.equals(FollowupSupport.hash(source)))
            throw new VariantScoreAnalysis.Unavailable("Restore the unmodified TreeMix 1.13 plotting_funcs.R with SHA-256 " + SOURCE_SHA256);
        manifest.put("plotting_funcs_sha256", SOURCE_SHA256);
        String rscript = FollowupSupport.executable(options.getOrDefault("rscript", "Rscript"));
        Path driver = work.resolve("render.R");
        try (var input = TreeMixPlotCli.class.getResourceAsStream("/org/jlinalg/treemix/render.R")) {
            if (input == null) throw new IOException("Rebuild the CLI with the TreeMix plotting driver");
            Files.copy(input, driver);
        }
        Path log = work.getParent().resolve("plot.log");
        var command = List.of(rscript, "--vanilla", driver.toString(), source.toString(), stem.toString(),
                panel, order == null ? "" : order.toString(), work.toString());
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException error) {
            throw new VariantScoreAnalysis.Unavailable("Could not launch R. Install R and set --rscript to its executable");
        }
        int code;
        try {
            code = process.waitFor();
        } finally {
            if (process.isAlive()) process.destroyForcibly();
        }
        if (code == 3)
            throw new VariantScoreAnalysis.Unavailable("Install RColorBrewer into the library used by " + rscript + ". See plot.log");
        if (code != 0)
            throw new IOException("Original plotting exited " + code + ". Inspect plot.log for the R error and supplied population names");
        Files.delete(driver);
        Path conditions = work.resolve("r-warnings.txt");
        if (Files.isRegularFile(conditions))
            warnings.add("Original R graphics emitted warnings. See r-warnings.txt and plot.log for the original messages.");
        manifest.put("runtime", Files.readAllLines(work.resolve("plot-runtime.txt")));
    }
}
