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

/** Pinned historical NS-Forest and P096 original analysis entry points. */
final class NSForestUpstream {
    private static final String RESOURCE = "/org/jlinalg/nsforest/";
    private static final String HELP = """
        nsforest original --input MATRIX.h5ad --cluster-column OBS_COLUMN --out NEW_DIR
          [--engine upstream|study] [--clusters FILE] [--trees N] [--jobs N] [--beta X]
          [--top-genes N] [--binary-genes N] [--evaluate-genes N] [--export-candidates]
          [--python PATH]
        Both engines fit the original one-versus-all random forests and evaluate marker sets.
        The upstream default is 1,000 trees. Study Script 15 defaults to 30,000.
        Use --jobs 1 or 2 on a shared machine. Supply one target cluster per line in --clusters.
        --export-candidates records the actual RF ranks and expression for nsforest select.
        """;

    private NSForestUpstream() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (raw.length == 1 || (raw.length == 2 && raw[1].equals("--help"))) {
            out.print(HELP);
            return 0;
        }
        try {
            List<String> args = new ArrayList<>(Arrays.asList(raw).subList(1, raw.length));
            // Accept a bare flag and an explicit boolean used by automated clients.
            for (int i=0; i<args.size(); i++)
                if (args.get(i).equals("--export-candidates") && (i+1==args.size() || args.get(i+1).startsWith("--")))
                    args.add(i+1, "true");
            Map<String,String> options = FollowupSupport.options(args.toArray(String[]::new),
                Set.of("input", "cluster-column", "out", "engine", "clusters", "trees", "jobs", "beta",
                       "top-genes", "binary-genes", "evaluate-genes", "export-candidates", "python"));
            FollowupSupport.required(options, "input");
            FollowupSupport.required(options, "cluster-column");
            String engine = options.getOrDefault("engine", "upstream");
            if (!Set.of("upstream", "study").contains(engine)) throw new IllegalArgumentException("Use --engine upstream or study.");
            boolean export = FollowupSupport.bool(options, "export-candidates", false);
            int[] code = {2};
            FollowupSupport.externalTransaction(options, "nsforest-original", (dir, manifest) -> {
                code[0] = runOriginal(dir, manifest, options, engine, export, err);
            });
            if (code[0] == 0) out.println("NS-Forest completed. See status.tsv and cluster-status.tsv.");
            return code[0];
        } catch (Exception exception) {
            err.println("FAIL2. " + exception.getMessage());
            return 2;
        }
    }

    private static int runOriginal(Path dir, Map<String,Object> manifest, Map<String,String> options,
                                   String engine, boolean export, PrintStream err) throws Exception {
        String name = engine.equals("study") ? "Script_15.py" : "nsforest_upstream.py";
        String expected = engine.equals("study") ? "6f52ef55f60fcf26d29e059bff9e50ae66b5856bfbcde7e19d5b43a7542c00fd"
            : "95671f7edd1ea6e5ac41f9bc2be039411ab6eb81820c1f345cf8412dcdac64fc";
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            copyResource(name, work.resolve("source.py"));
            copyResource("run_original.py", work.resolve("run_original.py"));
            if (!FollowupSupport.hash(work.resolve("source.py")).equals(expected))
                throw new IOException("Unexpected original NS-Forest source digest. Restore the verified JAR.");
            manifest.put("original_source", name);
            manifest.put("original_source_sha256", expected);
            manifest.put("runner_sha256", FollowupSupport.hash(work.resolve("run_original.py")));
            Path input = Path.of(options.get("input")).toAbsolutePath().normalize();
            String python = FollowupSupport.executable(options.getOrDefault("python", "python3"));
            List<String> command = new ArrayList<>(List.of(python, "-B", "run_original.py", "--input", input.toString(),
                "--engine", engine, "--cluster-column", options.get("cluster-column")));
            if (options.containsKey("clusters")) {
                Path clusters = Path.of(options.get("clusters")).toAbsolutePath().normalize();
                command.addAll(List.of("--clusters", clusters.toString()));
                if (Files.isRegularFile(clusters)) manifest.put("target_clusters_sha256", FollowupSupport.hash(clusters));
            }
            for (String key : List.of("trees","jobs","beta","top-genes","binary-genes","evaluate-genes"))
                if (options.containsKey(key)) command.addAll(List.of("--" + key, options.get(key)));
            if (export) command.add("--export-candidates");
            ProcessBuilder builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("original.log").toFile());
            builder.environment().putIfAbsent("MPLCONFIGDIR", work.resolve("matplotlib-cache").toString());
            builder.environment().putIfAbsent("NUMBA_CACHE_DIR", work.resolve("numba-cache").toString());
            Process process;
            try {
                process = builder.start();
            } catch (IOException exception) {
                return failed(dir, manifest, err, 3, "Install Python and the environment in UPSTREAM-ENVIRONMENT.lock or supply --python. " + exception.getMessage());
            }
            int original;
            try {
                original = process.waitFor();
            } catch (InterruptedException exception) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                Thread.currentThread().interrupt();
                throw exception;
            }
            manifest.put("original_exit_code", original);
            if (original != 0) {
                Path diagnostic = work.resolve("diagnostic.txt");
                String action = Files.isRegularFile(diagnostic) ? Files.readString(diagnostic).strip()
                    : "Inspect original.log. Verify the parameters, H5AD annotations, dependencies and available memory.";
                return failed(dir, manifest, err, original == 3 ? 3 : 2, action);
            }
            Path results = work.resolve("results");
            String status = Files.readString(results.resolve("status.tsv")).lines().skip(1).findFirst()
                .orElseThrow(() -> new IOException("Original execution produced no status.")).split("\t", -1)[1];
            for (String file : List.of("NSForest_supplementary.csv","NSForest_markers.csv","NSForest_results.csv",
                "candidate-ranks.tsv","candidate-expression.tsv.gz","cluster-status.tsv","runtime.json","WARNINGS.md","status.tsv")) {
                Path source = results.resolve(file);
                if (Files.isRegularFile(source)) Files.move(source, dir.resolve(file));
            }
            manifest.put("analysis_status", status);
            Path warning = dir.resolve("WARNINGS.md");
            if (Files.isRegularFile(warning)) err.println(Files.readString(warning).strip());
            return 0;
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static void copyResource(String name, Path target) throws IOException {
        try (InputStream source = NSForestUpstream.class.getResourceAsStream(RESOURCE + name)) {
            if (source == null) throw new IOException("Missing packaged NS-Forest resource " + name);
            Files.copy(source, target);
        }
    }

    private static int failed(Path dir, Map<String,Object> manifest, PrintStream err, int code, String message) throws IOException {
        String state = code == 3 ? "skipped" : "failed";
        String prefix = code == 3 ? "SKIP3. " : "FAIL2. ";
        String notice = message.startsWith(prefix) ? message : prefix + message;
        manifest.put("analysis_status", state);
        Files.writeString(dir.resolve("status.tsv"), "operation\tstatus\texit_code\noriginal\t" + state + "\t" + code + "\n");
        Files.writeString(dir.resolve("WARNINGS.md"), "# Original NS-Forest analysis " + state + "\n\n" + notice + "\n");
        err.println(notice);
        return code;
    }
}
