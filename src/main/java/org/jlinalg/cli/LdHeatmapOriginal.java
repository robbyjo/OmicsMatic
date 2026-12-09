/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the original R plotting package with either a named matrix or a hard-call table. */
final class LdHeatmapOriginal {
    private LdHeatmapOriginal() {}
    private static final Set<String> OPTIONS = Set.of("matrix", "genotypes", "positions", "measure",
            "palette", "colors", "flip", "library", "rscript", "timeout-seconds", "out");
    private static final String RESTORE = "Install LDheatmap 1.0-6 and dependencies using tools/literature/ldheatmap/install_original.sh, then supply --library DIR and --rscript PATH if needed";
    private static final String HELP = """
            ldheatmap original (--matrix SQUARE | --genotypes DOSAGES) --out NEW
              [--positions MARKER_POSITIONS] [--measure r2|dprime] [--palette gray|blueToRed | --colors FILE]
              [--flip false] [--library R_LIBRARY] [--rscript Rscript] [--timeout-seconds 1800]
            Supply tab- or comma-delimited files. A square LD matrix has matching row and column
            labels. For hard calls, the first column is sample and the remaining entries are
            0, 1, 2 or missing. Optional marker,position rows follow input marker order.
            Writes the upstream heatmap.pdf, upper-triangle matrix.tsv, cell-colors.tsv, positions.tsv,
            palette.tsv, omitted-markers.tsv and runtime.tsv. Without positions, the physical bar
            is omitted. A colors file has one #RRGGBB per line in high-to-low LD order.
            Check WARNINGS.md and analysis-status.json for skips, failures and warnings.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("LDheatmap", "original", options, out, err,
                    (dir, manifest, warnings) -> execute(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ldheatmap original --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> options, String key, Map<String,Object> manifest) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " input at " + path);
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        return path;
    }

    private static void execute(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        if (options.containsKey("matrix") == options.containsKey("genotypes"))
            throw new IOException("Supply exactly one of --matrix and --genotypes");
        String mode = options.containsKey("matrix") ? "matrix" : "genotypes";
        Path source = input(options, mode, manifest);
        String map = options.containsKey("positions") ? input(options, "positions", manifest).toString() : "";
        String measure = options.getOrDefault("measure", "r2");
        String palette = options.getOrDefault("palette", "gray");
        if (!Set.of("r2", "dprime").contains(measure)) throw new IOException("Choose --measure r2 or dprime");
        if (!Set.of("gray", "blueToRed").contains(palette)) throw new IOException("Choose --palette gray or blueToRed");
        if (options.containsKey("colors") && options.containsKey("palette"))
            throw new IOException("Choose either --palette or --colors");
        String paletteInput = options.containsKey("colors") ? input(options, "colors", manifest).toString() : palette;
        boolean flip = FollowupSupport.bool(options, "flip", false);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 1800, 1, 604800);
        Path driver = dir.resolve("ldheatmap-original.R");
        try (var resource = LdHeatmapOriginal.class.getResourceAsStream("/org/jlinalg/cli/ldheatmap-original.R")) {
            if (resource == null) throw new IOException("Missing packaged LDheatmap driver. Rebuild the executable");
            Files.copy(resource, driver);
        }
        String rscript = options.getOrDefault("rscript", "Rscript");
        if (rscript.contains("/") || rscript.contains("\\")) rscript = Path.of(rscript).toAbsolutePath().normalize().toString();
        Path log = dir.resolve("original.log");
        ProcessBuilder builder = new ProcessBuilder(rscript, "--vanilla", driver.toAbsolutePath().toString(), mode,
                source.toString(), map, measure, paletteInput, Boolean.toString(flip), dir.toAbsolutePath().toString());
        builder.directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (options.containsKey("library")) {
            Path library = Path.of(FollowupSupport.required(options, "library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(library)) throw new VariantScoreAnalysis.Unavailable("Missing R library. " + RESTORE);
            builder.environment().put("R_LIBS_USER", library.toString());
        }
        Process process;
        try { process = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch Rscript. " + RESTORE); }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Timed out. Check the input matrix size or increase --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        String detail = Files.readString(log).strip();
        if (detail.length() > 1500) detail = detail.substring(detail.length() - 1500);
        if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + RESTORE);
        if (process.exitValue() != 0) throw new IOException("Original LDheatmap failed. " + detail);
        for (String name : List.of("heatmap.pdf", "matrix.tsv", "positions.tsv", "cell-colors.tsv", "palette.tsv",
                "omitted-markers.tsv", "runtime.tsv")) {
            Path product = dir.resolve(name);
            if (!Files.isRegularFile(product) || Files.size(product) == 0) throw new IOException("Original runtime omitted " + name);
        }
        Path notices = dir.resolve("upstream-warnings.txt");
        warnings.addAll(Files.readAllLines(notices));
        Files.delete(notices);
        Files.delete(driver);
        manifest.put("source_commit", "d65416cb9839252cd8bdcc72e47d465d7736e755");
        manifest.put("release", "1.0-6");
        manifest.put("mode", mode);
        manifest.put("measure", measure);
        manifest.put("palette", options.containsKey("colors") ? "custom" : palette);
        manifest.put("flip", flip);
    }
}
