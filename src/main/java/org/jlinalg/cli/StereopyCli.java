/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Original Stereopy conversion and release-specific native GEM binning entry points. */
final class StereopyCli {
    private static final Set<String> VERSIONS = Set.of("0.12.1", "1.1.0", "1.5.1");

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        boolean nativeGem = operation.equals("stereopy-bin-gem");
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println(nativeGem ? """
                stereopy-bin-gem --input TISSUE.gem[.gz] --bin-size N --out NEW_DIR
                Java implementation of Stereopy 1.1.0 default sparse tissue-bin GEM aggregation.
                Requires geneID, x, y and MIDCounts, MIDCount or UMICount. Optional geneName and
                CellID/label affect missing-row filtering. Accepts integer counts and unsigned
                32-bit grid coordinates. Exon counts are separate from the expression count.
                Outputs results/matrix.mtx.gz (spots x genes), spots.tsv and genes.tsv.
                For cell segmentation, alternate options or a complete H5AD use stereopy-convert.
                """ : """
                stereopy-convert --input FILE --format gef|gem --version 0.12.1|1.1.0|1.5.1
                    [--bin-type bins|cell_bins] [--bin-size N] [--cal-qc] [--raw-checkpoint] [--flavor scanpy|seurat] [--python EXE] --out NEW_DIR
                Uses the selected original Stereopy edition and its installed GEFpy for GEF input.
                Tissue bins default to 100. Cell bins retain their original segmentation.
                Optional cal_qc precedes raw_checkpoint. Flavor defaults to scanpy; seurat writes the original
                Seurat-flavor H5AD. Outputs results/section.h5ad and runtime.json.
                Missing/incompatible runtime: exit 3, WARNINGS.md and installation guidance.
                Segmented GEF counts are verified against source cellExp and per-cell totals.
                Inconsistent counts or conversion failure: exit 2; inspect stereopy.log before retrying.
                """);
            return 0;
        }
        try {
            var argv = new ArrayList<>(List.of(args));
            if (!nativeGem) for (String flag : List.of("--raw-checkpoint", "--cal-qc")) {
                if (argv.remove(flag)) { argv.add(flag); argv.add("true"); }
            }
            var opts = options(argv.toArray(String[]::new), nativeGem ? Set.of("input", "bin-size", "out") :
                    Set.of("input", "format", "version", "bin-size", "bin-type", "raw-checkpoint", "cal-qc", "flavor", "python", "out"));
            int size = Integer.parseInt(opts.getOrDefault("bin-size", "100"));
            if (size <= 0) throw new IllegalArgumentException("--bin-size must be a positive integer.");
            Path input = CommotCli.inputFile(opts, "input");
            int[] status = {0};
            externalTransaction(opts, operation, (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                Path results = Files.createDirectory(work.resolve("results"));
                try {
                    if (nativeGem) {
                        manifest.put("reference_version", "1.1.0");
                        manifest.put("bin_size", size);
                        StereopyGem.bin(input, size, work, results, manifest);
                    } else {
                        status[0] = convert(input, size, opts, work, results, dir, manifest, err);
                    }
                    if (status[0] == 0) {
                        Object original = ((Map<?,?>) manifest.get("input_sha256")).get("input");
                        if (!(original instanceof String digest)) throw new IOException("Missing original input checksum.");
                        RegenieRuntime.verify(Map.of(input, digest));
                        Files.move(results, dir.resolve("results"));
                        Path warnings = dir.resolve("results/WARNINGS.md");
                        if (Files.isRegularFile(warnings)) {
                            Files.copy(warnings, dir.resolve("WARNINGS.md"));
                            err.print(Files.readString(warnings));
                        }
                        manifest.put("analysis_status", Files.isRegularFile(warnings) ? "completed-with-warnings" : "completed");
                    }
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    status[0] = report(dir, manifest, err, 2, e.toString());
                } finally {
                    PredictDbTraining.remove(work);
                }
            });
            if (status[0] == 0) out.println("Wrote Stereopy results to " + opts.get("out"));
            return status[0];
        } catch (Exception e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }

    private static int convert(Path input, int size, Map<String,String> opts, Path work, Path results, Path dir,
                               Map<String,Object> manifest, PrintStream err) throws Exception {
        String ver = required(opts, "version");
        String format = required(opts, "format");
        String flavor = opts.getOrDefault("flavor", "scanpy");
        if (!Set.of("scanpy", "seurat").contains(flavor)) throw new IOException("Use --flavor scanpy|seurat.");
        String type = opts.getOrDefault("bin-type", "bins");
        if (!VERSIONS.contains(ver)) throw new IOException("Supported Stereopy editions: 0.12.1, 1.1.0, 1.5.1.");
        if (!Set.of("gem", "gef").contains(format) || !Set.of("bins", "cell_bins").contains(type))
            throw new IOException("Use --format gem|gef and --bin-type bins|cell_bins.");
        Path bridge = copyBridge(work, "stereopy_convert.py");
        if (format.equals("gef") && type.equals("cell_bins"))
            manifest.put("cell_integrity_guard_sha256", hash(copyBridge(work, "stereopy_cell_counts.py")));
        String python = opts.get("python");
        if (python == null) {
            Path known = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "stereopy", ver, "bin", "python");
            python = Files.isExecutable(known) ? known.toString() : RegenieRuntime.windows() ? "python" : "python3";
        }
        python = executable(python);
        manifest.put("bridge_sha256", hash(bridge));
        manifest.put("requested_version", ver);
        manifest.put("python", python);
        List<String> cmd = new ArrayList<>(List.of(python, "-B", bridge.toString(), "--input", input.toString(),
                "--format", format, "--flavor", flavor, "--version", ver, "--bin-type", type, "--bin-size", Integer.toString(size),
                "--out", results.toString()));
        if (opts.containsKey("cal-qc")) cmd.add("--cal-qc");
        if (opts.containsKey("raw-checkpoint")) cmd.add("--raw-checkpoint");
        Path log = dir.resolve("stereopy.log");
        String setup = "Select a working --python interpreter with stereopy==" + ver
                + " and its release-compatible dependencies (including GEFpy for GEF input).";
        Process child;
        try {
            child = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            return report(dir, manifest, err, 3, "Could not launch " + python + ". " + setup);
        }
        int exit;
        try { exit = child.waitFor(); }
        catch (InterruptedException interrupted) {
            child.descendants().forEach(ProcessHandle::destroyForcibly);
            child.destroyForcibly();
            child.waitFor();
            throw interrupted;
        }
        manifest.put("runtime_exit_code", exit);
        if (exit != 0) {
            return report(dir, manifest, err, exit == 3 ? 3 : 2, failureMessage(log, ver, exit, setup));
        }
        Path output = results.resolve("section.h5ad");
        if (!Files.isRegularFile(output, LinkOption.NOFOLLOW_LINKS) || Files.size(output) == 0
                || !ver.equals(RegenieRuntime.object(results.resolve("runtime.json")).get("stereopy_version")))
            throw new IOException("Conversion did not produce a verified H5AD and version record.");
        return 0;
    }

    private static final java.util.regex.Pattern PYTHON_EXCEPTION = java.util.regex.Pattern.compile(
            "(?:[A-Za-z_][A-Za-z0-9_]*\\.)*[A-Za-z0-9_]*(?:Error|Exception)(?::.*)?");

    static String failureMessage(Path log, String version, int exit, String setup) throws IOException {
        String last = "No runtime message.";
        String cause = null;
        try (var reader = Files.newBufferedReader(log)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                last = line;
                // A native reader can flush ordinary status lines after Python prints its exception.
                if (PYTHON_EXCEPTION.matcher(line).matches()
                        || line.startsWith("Select a Python environment with stereopy==")
                        || line.startsWith("The Stereopy runtime or its native libraries could not load:")) {
                    cause = line;
                }
            }
        }
        String message = cause == null ? last : cause;
        if (exit == 3) return message + " " + setup;
        if (version.equals("0.12.1") && message.equals("Exception: convert to AnnData should have raw data"))
            return message + ". Rerun with --raw-checkpoint to supply the raw data required by Stereopy 0.12.1.";
        return message + " Verify the input type, bin availability and source schema.";
    }

    private static Path copyBridge(Path work, String name) throws IOException {
        Path file = work.resolve(name);
        try (var resource = StereopyCli.class.getResourceAsStream("/org/jlinalg/omics/stereopy/" + name)) {
            if (resource == null) throw new IOException("Packaged Stereopy resource missing: " + name);
            Files.copy(resource, file);
        }
        return file;
    }

    private static int report(Path dir, Map<String,Object> manifest, PrintStream err, int status, String message) throws IOException {
        String text = (status == 3 ? "SKIPPED. " : "ERROR. ") + message + "\nInspect stereopy.log when present and rerun in a new output directory.";
        manifest.put("analysis_status", status == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# Warnings and required actions\n\n" + text + "\n");
        err.println(text);
        return status;
    }

    private StereopyCli() {}
}
