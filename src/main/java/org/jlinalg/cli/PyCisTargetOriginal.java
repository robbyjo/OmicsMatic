/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Runs the separately installed academic pycisTarget 1.0a2 APIs. */
final class PyCisTargetOriginal {
    private static final List<String> INPUTS = List.of("sets", "database", "annotations", "tss");
    private static final Set<String> OPTIONS = Set.of("method", "sets", "database", "annotations",
        "out", "python", "collection", "target", "tss", "region-mode", "max-background");
    private static final String HELP = """
        pycistarget original --method dem|cistarget --sets SETS.tsv --database DB.feather
          --annotations MOTIFS.tbl --out NEW [--python PATH] [--collection NAME] [--target SET]
          [--tss TSS.tsv] [--region-mode all|without-promoters] [--max-background 500]
        Provide BED coordinates in columns set,chrom,start,end and optional collection.
        Select one collection when several are supplied. Other sets in that collection form
        the candidate DEM background even when --target selects a single result.
        TSS columns chrom,tss specify the unshifted numeric transcription starts from BioMart.
        Supply TSS for promoter-balanced DEM background or for the ±500 bp exclusion.
        The upstream unbalanced selector can exceed --max-background. See WARNINGS.md.
        Supply the private Python installation and local human ranking or score database.
        """;

    private PyCisTargetOriginal() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (raw.length == 0 || Arrays.equals(raw, new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(raw, OPTIONS);
            for (String key : List.of("sets", "database", "annotations", "method", "out"))
                FollowupSupport.required(options, key);
            if (!Set.of("dem", "cistarget").contains(options.get("method")))
                throw new IllegalArgumentException("Choose --method dem or cistarget.");
            int[] exit = {2};
            FollowupSupport.externalTransaction(options, "pycistarget-original", (dir, manifest) ->
                exit[0] = execute(dir, manifest, options, err));
            if (exit[0] == 0) out.println("Original pycisTarget finished. See summary.tsv and runtime.json.");
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage());
            return 2;
        }
    }

    private static int execute(Path dir, Map<String,Object> manifest, Map<String,String> options,
                               PrintStream err) throws Exception {
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            Path runner = work.resolve("original.py");
            try (InputStream in = PyCisTargetOriginal.class.getResourceAsStream("/org/jlinalg/pycistarget/original.py")) {
                if (in == null) throw new IOException("Missing packaged pycisTarget runner. Rebuild the JAR.");
                Files.copy(in, runner);
            }
            manifest.put("runner_sha256", FollowupSupport.hash(runner));
            List<String> command = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("python", "python3")),
                "-B", runner.toString()));
            for (var option : options.entrySet()) {
                String key = option.getKey();
                if (key.equals("python") || key.equals("out")) continue;
                String value = option.getValue();
                if (INPUTS.contains(key)) value = Path.of(value).toAbsolutePath().normalize().toString();
                command.addAll(List.of("--" + key, value));
            }
            ProcessBuilder pb = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("original.log").toFile());
            // The original background sampler starts from a Python set before using its own seed.
            pb.environment().put("PYTHONHASHSEED", "0");
            pb.environment().put("NUMBA_CACHE_DIR", work.resolve("cache").toString());
            Process child;
            try {
                child = pb.start();
            } catch (IOException unavailable) {
                return finish(dir, manifest, err, 3, "Supply --python pointing to a private pycisTarget 1.0a2 environment. " + unavailable.getMessage());
            }
            int code;
            try {
                code = child.waitFor();
            } catch (InterruptedException interrupted) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                Thread.currentThread().interrupt();
                throw interrupted;
            }
            manifest.put("original_exit_code", code);
            if (code != 0) {
                Path reason = work.resolve("diagnostic.txt");
                return finish(dir, manifest, err, code == 3 ? 3 : 2, Files.exists(reason)
                    ? Files.readString(reason).strip() : "Inspect original.log and confirm memory, inputs and package versions.");
            }
            for (String file : List.of("summary.tsv", "effective-regions.tsv", "mapping.tsv", "enrichment.tsv",
                "motif-hits.tsv", "cistromes.tsv", "runtime.json")) Files.move(work.resolve(file), dir.resolve(file));
            Path warning = work.resolve("WARNINGS.md");
            if (Files.exists(warning)) {
                Files.move(warning, dir.resolve("WARNINGS.md"));
                err.println(Files.readString(dir.resolve("WARNINGS.md")).strip());
            }
            return finish(dir, manifest, err, 0, "");
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static int finish(Path dir, Map<String,Object> manifest, PrintStream err, int code, String reason) throws IOException {
        String state = code == 0 ? "completed" : code == 3 ? "skipped" : "failed";
        manifest.put("analysis_status", state);
        Files.writeString(dir.resolve("status.tsv"), "operation\tstatus\texit_code\noriginal\t" + state + "\t" + code + "\n");
        if (code != 0) {
            String message = (code == 3 ? "SKIP3. " : "FAIL2. ") + reason;
            Files.writeString(dir.resolve("WARNINGS.md"), "# Original pycisTarget analysis " + state + "\n\n" + message + "\n");
            err.println(message);
        }
        return code;
    }
}
