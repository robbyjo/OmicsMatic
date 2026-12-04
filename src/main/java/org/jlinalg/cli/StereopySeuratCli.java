/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Runs the original Stereopy H5AD-to-Seurat converter on a private input copy. */
final class StereopySeuratCli {
    private static final List<String> PRODUCTS = List.of("section.rds", "runtime.json");
    private static final String SCRIPT_SHA = "509cf94a0aca7065533476d4389410b97ca86788e50a144bfc823a71c9ac0565";
    private static final String SETUP = "Use --rscript to select R with Seurat 4, SeuratObject 4, SeuratDisk, "
            + "argparser, rjson, dplyr, ggplot2, hdf5r, rhdf5, stringr and jsonlite. Pass the upstream Stereopy revision 562aa735 "
            + "docs/source/_static/h5ad2rds.R with --script. See docs/stereopy.md.";

    private StereopySeuratCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    stereopy-seurat --input SECTION.h5ad --script h5ad2rds.R --out NEW_DIR [--rscript Rscript]
                    Converts a count-based Stereopy H5AD with x and y observation columns to a Seurat RDS.
                    The original R script runs on a private copy. Image availability depends on the input.
                    See results/section.rds and results/runtime.json, or WARNINGS.md for required actions.
                    """);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "out", "script", "rscript"));
            int[] code = {0};
            externalTransaction(opts, "stereopy-seurat", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    code[0] = convert(opts, dir, work, manifest);
                } catch (InterruptedException interrupted) {
                    Thread.currentThread().interrupt();
                    throw interrupted;
                } catch (IOException | IllegalArgumentException failure) {
                    code[0] = warn(dir, manifest, 2, failure.getMessage());
                } finally {
                    PredictDbTraining.remove(work);
                }
                if (code[0] != 0) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            });
            if (code[0] == 0) out.println("Wrote the Seurat RDS to " + opts.get("out") + "/results/section.rds");
            return code[0];
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
            return 2;
        }
    }

    private static int convert(Map<String,String> opts, Path dir, Path work, Map<String,Object> manifest)
            throws IOException, InterruptedException {
        Path input = CommotCli.inputFile(opts, "input");
        if (!opts.containsKey("script") || !Files.isRegularFile(Path.of(opts.get("script"))))
            return warn(dir, manifest, 3, "The original conversion script is missing. " + SETUP);
        Path script = CommotCli.inputFile(opts, "script");
        if (!SCRIPT_SHA.equals(hash(script)))
            return warn(dir, manifest, 3, "The script differs from the pinned upstream source (SHA-256 " + SCRIPT_SHA + "). " + SETUP);
        Path privateScript = Files.copy(script, work.resolve("upstream.R"));
        // SeuratDisk writes a sibling file and resolves symlinks. A regular copy protects the original input directory.
        Path copy = Files.copy(input, work.resolve("section.h5ad"));
        String inputHash = hash(copy);
        var initial = (Map<?,?>) manifest.get("input_sha256");
        if (!inputHash.equals(initial.get("input")) || !SCRIPT_SHA.equals(hash(privateScript)))
            throw new IOException("The input or script changed during staging. Retry with stable files.");
        manifest.put("input_sha256", Map.of("input", inputHash, "script", SCRIPT_SHA));
        Path bridge = work.resolve("convert.R");
        try (var resource = StereopySeuratCli.class.getResourceAsStream("stereopy_seurat.R")) {
            if (resource == null) throw new IOException("The converter is missing from this JAR. Use the complete distribution.");
            Files.copy(resource, bridge);
        }
        Path result = Files.createDirectory(work.resolve("results"));
        String rscript = executable(opts.getOrDefault("rscript", "Rscript"));
        manifest.put("rscript", rscript);
        manifest.put("bridge_sha256", hash(bridge));
        var command = List.of(rscript, "--vanilla", bridge.toString(), privateScript.toString(), copy.toString(), result.toString());
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("stereopy-seurat.log").toFile());
        Process process;
        try {
            process = builder.start();
        } catch (IOException unavailable) {
            return warn(dir, manifest, 3, "Could not start " + rscript + ". " + SETUP);
        }
        int exit;
        try {
            exit = process.waitFor();
        } catch (InterruptedException interrupted) {
            process.descendants().forEach(ProcessHandle::destroyForcibly);
            process.destroyForcibly();
            process.waitFor();
            throw interrupted;
        }
        manifest.put("runtime_exit_code", exit);
        if (exit != 0) {
            String detail;
            try (var lines = Files.lines(dir.resolve("stereopy-seurat.log"))) {
                detail = lines.filter(s -> s.startsWith("SKIPPED.") || s.startsWith("ERROR."))
                        .reduce((first, last) -> last).orElse("The R conversion failed.");
            }
            return warn(dir, manifest, exit == 3 ? 3 : 2, detail + " Inspect stereopy-seurat.log. " + SETUP);
        }
        for (String name : PRODUCTS) {
            Path product = result.resolve(name);
            if (!Files.isRegularFile(product, LinkOption.NOFOLLOW_LINKS) || Files.size(product) == 0)
                throw new IOException("R did not produce a complete " + name + ". Inspect stereopy-seurat.log.");
        }
        RegenieRuntime.verify(Map.of(input, inputHash, script, SCRIPT_SHA));
        Path published = Files.createDirectory(dir.resolve("results"));
        for (String name : PRODUCTS) Files.move(result.resolve(name), published.resolve(name));
        manifest.put("analysis_status", "completed");
        return 0;
    }

    private static int warn(Path dir, Map<String,Object> manifest, int code, String detail) throws IOException {
        String status = code == 3 ? "SKIPPED" : "ERROR";
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# Warnings and required actions\n\n" + status + ". " + detail
                + "\nRerun in a new output directory after addressing the issue.\n");
        return code;
    }
}
