/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** Run one release-checked statsmodels process for the whole input table. */
final class StatsmodelsOriginal {
    private StatsmodelsOriginal() {}

    static void run(String python, String version, Path input, Path dir, Map<String,String> options,
                    Map<String,Object> manifest, List<String> warnings) throws IOException, InterruptedException {
        Path work = Files.createDirectory(dir.resolve("statsmodels-worker"));
        try {
            Path script = work.resolve("regression.py");
            try (var resource = StatsmodelsOriginal.class.getResourceAsStream("/org/jlinalg/statsmodels/regression.py")) {
                if (resource == null) throw new IOException("Packaged statsmodels worker is missing. Rebuild the CLI");
                Files.copy(resource, script);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(script));
            List<String> command = new ArrayList<>(List.of(FollowupSupport.executable(python), "-B",
                    script.toAbsolutePath().toString(), input.toAbsolutePath().toString(), version));
            for (String name : List.of("method", "response", "predictors", "by", "intercept", "freq-weights",
                    "group", "family", "correlation")) {
                if (options.containsKey(name)) command.add("--" + name + "=" + options.get(name));
            }
            Process child;
            try {
                child = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(work.resolve("original.log").toFile()).start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch the selected Python interpreter. "
                        + "Pass --python with statsmodels==" + version + " installed");
            }
            int code;
            try {
                code = child.waitFor();
            } catch (InterruptedException e) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                throw e;
            }
            manifest.put("worker_exit_code", code);
            if (code != 0) {
                Path problem = work.resolve("problem.txt");
                String message = Files.isRegularFile(problem) ? Files.readString(problem).strip()
                        : "Original statsmodels exited with code " + code + ". Check the interpreter and model inputs";
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(message);
                throw new IOException(message);
            }
            for (String product : List.of("coefficients.tsv", "fit.tsv", "runtime.json")) {
                if (!Files.isRegularFile(work.resolve(product))) throw new IOException("Original statsmodels omitted " + product);
                Files.move(work.resolve(product), dir.resolve(product));
            }
            warnings.addAll(Files.readAllLines(work.resolve("warnings.txt")));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }
}
