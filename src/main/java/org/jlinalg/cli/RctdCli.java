/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Run the original spacexr cell-type decomposition using explicit spatial and reference inputs. */
final class RctdCli {
    private static final String VERSION = "2.2.1";
    private static final Set<String> OPTIONS = Set.of("edition", "mode", "spatial-rds", "reference-rds",
            "spatial-counts", "reference-counts", "coordinates", "cell-types", "cell-type-levels", "spatial-format", "reference-format",
            "spatial-features", "reference-features", "spatial-barcodes", "reference-barcodes",
            "spatial-umi", "reference-umi", "cores", "seed", "umi-min", "umi-max", "umi-min-sigma",
            "counts-min", "min-cells-per-type", "gene-cutoff", "fc-cutoff", "gene-cutoff-reg", "fc-cutoff-reg",
            "rscript", "r-library", "out");
    private static final String HELP = """
            rctd --spatial-rds SpatialRNA.rds --reference-rds Reference.rds --mode full|doublet --out NEW_DIR
              [--edition 2.2.1] [--cores N] [--seed N] [--rscript PATH] [--r-library DIR]
            Each RDS input can instead be built from counts in the same run.
              --spatial-counts COUNTS --coordinates SPOT_X_Y.tsv [--spatial-umi TOTALS.tsv]
              --reference-counts COUNTS --cell-types CELL_TYPE.tsv [--reference-umi TOTALS.tsv]
            Counts are genes by cells or spots. TSV is the default. For Matrix Market counts supply
              --spatial-format mtx --spatial-features GENES.txt --spatial-barcodes SPOTS.txt
              --reference-format mtx --reference-features GENES.txt --reference-barcodes CELLS.txt
            Coordinates require spot_id, x, y. Reference labels require cell_id, cell_type.
            An optional --cell-type-levels FILE preserves the original reference factor order (one label per line).
            Optional totals require spot_id or cell_id followed by umi. Axis files contain one identifier per line.
            Original model defaults apply to unspecified options. Doublet is the default mode.
              [--umi-min N] [--umi-max N] [--umi-min-sigma N] [--counts-min N] [--min-cells-per-type N]
              [--gene-cutoff X] [--fc-cutoff X] [--gene-cutoff-reg X] [--fc-cutoff-reg X]
            Inspect results/weights.tsv, fitted.rds, runtime.json and WARNINGS.md. Doublet mode also writes
            classifications.tsv and two-type-weights.tsv, including original rejected spots.
            """;
    private RctdCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, OPTIONS);
            int[] code = {0};
            externalTransaction(opts, "rctd", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    code[0] = analyze(opts, dir, work, manifest);
                } catch (IOException | IllegalArgumentException failure) {
                    code[0] = warn(dir, manifest, 2, failure.getMessage());
                } finally {
                    PredictDbTraining.remove(work);
                }
                if (Files.exists(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            });
            if (code[0] == 0) out.println("RCTD products written to " + opts.get("out") + "/results");
            return code[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("ERROR. RCTD was interrupted. Rerun in a new output directory.");
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
        }
        return 2;
    }

    private static List<String> inputs(Map<String,String> opts, String side, String metadata) {
        String rds = side + "-rds";
        String counts = side + "-counts";
        String features = side + "-features";
        String barcodes = side + "-barcodes";
        String format = side + "-format";
        String umi = side + "-umi";
        if (opts.containsKey(rds)) {
            for (String key : List.of(counts, metadata, features, barcodes, format, umi)) {
                if (opts.containsKey(key)) throw new IllegalArgumentException("--" + key + " cannot accompany --" + rds);
            }
            if (side.equals("reference") && opts.containsKey("cell-type-levels"))
                throw new IllegalArgumentException("--cell-type-levels requires raw reference counts.");
            return List.of(rds);
        }
        if (!opts.containsKey(counts)) throw new IllegalArgumentException("Supply --" + rds + " or --" + counts + ".");
        var names = new ArrayList<>(List.of(counts, metadata));
        switch (opts.getOrDefault(format, "tsv")) {
            case "mtx" -> names.addAll(List.of(features, barcodes));
            case "tsv" -> {
                if (opts.containsKey(features) || opts.containsKey(barcodes))
                    throw new IllegalArgumentException("Supply --" + format + " mtx for separate axis files.");
            }
            default -> throw new IllegalArgumentException("Choose tsv or mtx for --" + format);
        }
        if (opts.containsKey(umi)) names.add(umi);
        if (side.equals("reference") && opts.containsKey("cell-type-levels")) names.add("cell-type-levels");
        return names;
    }

    private static int analyze(Map<String,String> opts, Path dir, Path work, Map<String,Object> manifest)
            throws IOException, InterruptedException {
        if (!VERSION.equals(opts.getOrDefault("edition", VERSION)))
            throw new IllegalArgumentException("Select original spacexr edition " + VERSION + ".");
        String mode = opts.getOrDefault("mode", "doublet");
        if (!Set.of("full", "doublet").contains(mode)) throw new IllegalArgumentException("Use --mode full or doublet.");
        for (String name : List.of("cores", "min-cells-per-type"))
            if (opts.containsKey(name)) integer(opts, name, 1, 1, Integer.MAX_VALUE);
        for (String name : List.of("seed", "umi-min", "umi-max", "umi-min-sigma", "counts-min"))
            if (opts.containsKey(name)) integer(opts, name, 0, 0, Integer.MAX_VALUE);
        for (String name : List.of("gene-cutoff", "fc-cutoff", "gene-cutoff-reg", "fc-cutoff-reg"))
            if (number(opts, name, 0) < 0) throw new IllegalArgumentException("--" + name + " must be nonnegative.");
        if (integer(opts, "umi-min", 100, 0, Integer.MAX_VALUE) > integer(opts, "umi-max", 20000000, 0, Integer.MAX_VALUE))
            throw new IllegalArgumentException("--umi-min exceeds --umi-max.");
        var names = new ArrayList<>(inputs(opts, "spatial", "coordinates"));
        names.addAll(inputs(opts, "reference", "cell-types"));
        var byRole = new LinkedHashMap<String,String>();
        ((Map<?,?>) manifest.get("input_sha256")).forEach((k,v) -> byRole.put(k.toString(), v.toString()));
        var hashes = new LinkedHashMap<Path,String>();
        var bridgeOpts = new LinkedHashMap<>(opts);
        bridgeOpts.put("mode", mode);
        for (String name : names) {
            Path path = CommotCli.inputFile(opts, name);
            String sha = byRole.containsKey(name) ? byRole.get(name) : hash(path);
            byRole.put(name, sha);
            hashes.put(path, sha);
            bridgeOpts.put(name, path.toString());
        }
        manifest.put("input_sha256", byRole);
        manifest.put("edition", VERSION);
        String setup = "Install original spacexr 2.2.1, Matrix and jsonlite and select the compatible --rscript and --r-library.";
        if (opts.containsKey("r-library")) {
            Path lib = Path.of(required(opts, "r-library"));
            if (!Files.isDirectory(lib)) return warn(dir, manifest, 3, "R library directory is unavailable. " + setup);
            bridgeOpts.put("r-library", lib.toRealPath().toString());
        }
        Path known = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "spacexr", VERSION, "bin", "Rscript");
        String rscript = executable(opts.getOrDefault("rscript", Files.isExecutable(known) ? known.toString() : "Rscript"));
        Path result = Files.createDirectory(work.resolve("results"));
        Path script = work.resolve("rctd.R");
        try (var in = RctdCli.class.getResourceAsStream("rctd.R")) {
            if (in == null) throw new IOException("Use the complete JAR containing the RCTD bridge.");
            Files.copy(in, script);
        }
        manifest.put("bridge_sha256", hash(script));
        manifest.put("rscript", rscript);
        bridgeOpts.remove("out");
        bridgeOpts.remove("rscript");
        var command = new ArrayList<>(List.of(rscript, "--vanilla", script.toString(), result.toString()));
        bridgeOpts.forEach((k,v) -> {command.add(k); command.add(v);});
        Process p;
        try {
            p = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("rctd.log").toFile()).start();
        } catch (IOException failure) {
            return warn(dir, manifest, 3, "Could not start " + rscript + ". " + setup);
        }
        int status;
        try {
            status = p.waitFor();
        } catch (InterruptedException interrupted) {
            OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
            p.destroyForcibly();
            p.waitFor();
            throw interrupted;
        }
        manifest.put("runtime_exit_code", status);
        if (status != 0) {
            Path cause = result.resolve("diagnostic.txt");
            String reason = Files.isRegularFile(cause) ? Files.readString(cause).strip() : "R exited " + status + ".";
            return warn(dir, manifest, status == 3 ? 3 : 2, reason + " Inspect rctd.log. "
                    + (status == 3 ? setup : "Check count scales, overlapping genes, cell labels, spot coordinates and filtering thresholds."));
        }
        var outputs = new ArrayList<>(List.of("weights.tsv", "fitted.rds", "runtime.json", "spot-status.tsv"));
        if (mode.equals("doublet")) outputs.addAll(List.of("classifications.tsv", "two-type-weights.tsv"));
        for (String name : outputs) {
            Path path = result.resolve(name);
            if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) || Files.size(path) == 0)
                throw new IOException("Incomplete RCTD product " + name + ". Inspect rctd.log.");
        }
        RegenieRuntime.verify(hashes);
        Path notes = result.resolve("WARNINGS.md");
        if (Files.exists(notes)) Files.move(notes, dir.resolve("WARNINGS.md"));
        Files.move(result, dir.resolve("results"));
        manifest.put("analysis_status", Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
        return 0;
    }

    private static int warn(Path dir, Map<String,Object> manifest, int code, String message) throws IOException {
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# RCTD warnings and required actions\n\n"
                + (code == 3 ? "SKIPPED. " : "ERROR. ") + message + "\nRerun in a new output directory.\n");
        return code;
    }
}
