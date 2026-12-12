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

/** Version-checked calls to scipy.stats on independently identified samples or matched pairs. */
final class ScipyStatsTest {
    static final String HELP = """
            scipy-stats test --method METHOD --input VALUES.tsv[.gz] --groups A,B[,C] --out NEW
              [--reference-version 1.8.0|1.10.0|1.10.1|1.11.4] [--python EXE] [--missing error|omit]
            Input header: feature, group, sample, value (tab-separated). Paired tests match sample IDs.
            Methods: mannwhitneyu, levene, ttest-ind, ttest-rel, f-oneway, kruskal, wilcoxon.
            Rank/t tests accept --alternative two-sided|less|greater. Ranks accept --calculation
            auto|exact|asymptotic and --continuity true|false. Wilcoxon accepts --zero-method
            wilcox|pratt|zsplit. Levene accepts --center median|mean|trimmed and optional
            --proportion-to-cut FRACTION for trimmed. Independent t accepts --equal-variance true|false.
            Default runtime: SciPy 1.11.4. Supply a Python environment with the selected release.
            Results, denominators and diagnostics are recorded separately for each feature.
            """;
    private static final Set<String> OPTIONS = Set.of("method", "input", "groups", "out", "reference-version", "python",
            "missing", "alternative", "calculation", "continuity", "zero-method", "center", "proportion-to-cut", "equal-variance");
    private static final Set<String> VERSIONS = Set.of("1.8.0", "1.10.0", "1.10.1", "1.11.4");
    private static final Set<String> METHODS = Set.of("mannwhitneyu", "levene", "ttest-ind", "ttest-rel",
            "f-oneway", "kruskal", "wilcoxon");
    private static final List<String> PRODUCTS = List.of("tests.tsv", "group-counts.tsv", "diagnostics.tsv", "runtime.json");

    private ScipyStatsTest() { }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (raw.length < 2 || Arrays.stream(raw).anyMatch(s -> s.equals("--help") || s.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(raw, 1, raw.length), OPTIONS);
            Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
            FollowupSupport.required(options, "groups");
            FollowupSupport.required(options, "out");
            String method = FollowupSupport.required(options, "method");
            if (!METHODS.contains(method)) throw new IllegalArgumentException("Choose a listed --method");
            String version = options.getOrDefault("reference-version", "1.11.4");
            if (!VERSIONS.contains(version)) throw new IllegalArgumentException("Choose a listed --reference-version");
            int[] code = {2};
            FollowupSupport.externalTransaction(options, "scipy-stats-test", (dir, manifest) ->
                    code[0] = execute(input, version, dir, manifest, options, err));
            if (code[0] == 0) out.println("SciPy finished. See tests.tsv, group-counts.tsv and diagnostics.tsv.");
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scipy-stats test --help.");
            return 2;
        }
    }

    private static int execute(Path input, String version, Path dir, Map<String,Object> manifest,
                               Map<String,String> options, PrintStream err) throws Exception {
        manifest.put("selected_scipy_version", version);
        if (!Files.isRegularFile(input) || !Files.isReadable(input)) {
            return finish(dir, manifest, err, 3, "Supply a readable --input TSV and retry in a new output directory.");
        }
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            Path script = work.resolve("group_tests.py");
            try (InputStream resource = ScipyStatsTest.class.getResourceAsStream("/org/jlinalg/scipy/group_tests.py")) {
                if (resource == null) throw new IOException("Missing SciPy worker. Rebuild the OmicsMatic JAR");
                Files.copy(resource, script);
            }
            manifest.put("runner_sha256", FollowupSupport.hash(script));
            manifest.put("input_sha256", FollowupSupport.hash(input));
            List<String> command = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("python", "python3")),
                    "-B", script.toString(), "--input", input.toString(), "--reference-version", version));
            for (var option : options.entrySet()) {
                if (!Set.of("python", "input", "out", "reference-version").contains(option.getKey())) {
                    command.addAll(List.of("--" + option.getKey(), option.getValue()));
                }
            }
            Process process;
            try {
                process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(dir.resolve("original.log").toFile()).start();
            } catch (IOException ex) {
                return finish(dir, manifest, err, 3, "Supply --python with scipy==" + version + " installed. " + ex.getMessage());
            }
            int code;
            try {
                code = process.waitFor();
            } catch (InterruptedException ex) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                Thread.currentThread().interrupt();
                throw ex;
            }
            manifest.put("worker_exit_code", code);
            boolean completeProducts = PRODUCTS.stream().allMatch(name -> Files.isRegularFile(work.resolve(name)));
            if (completeProducts) {
                for (String product : PRODUCTS) Files.move(work.resolve(product), dir.resolve(product));
            } else if (code == 0) {
                return finish(dir, manifest, err, 2, "The worker omitted required outputs. Inspect original.log and retry.");
            }
            Path warnings = work.resolve("warnings.txt");
            String message = Files.exists(warnings) ? Files.readString(warnings).strip() : "";
            if (code != 0 && message.isEmpty()) message = "Inspect original.log, verify the environment and input, then retry.";
            return finish(dir, manifest, err, code == 3 ? 3 : code == 0 ? 0 : 2, message);
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static int finish(Path dir, Map<String,Object> manifest, PrintStream err, int code, String text) throws IOException {
        String status = code == 0 ? "completed" : code == 3 ? "skipped" : "failed";
        manifest.put("analysis_status", status);
        Files.writeString(dir.resolve("status.tsv"), "operation\tstatus\texit_code\ntest\t" + status + "\t" + code + "\n");
        if (!text.isEmpty()) {
            String label = code == 0 ? "WARNING. " : code == 3 ? "SKIP3. " : "FAIL2. ";
            String note = label + text;
            Files.writeString(dir.resolve("WARNINGS.md"), "# SciPy group test " + status + "\n\n" + note + "\n");
            err.println(note);
        }
        return code;
    }
}
