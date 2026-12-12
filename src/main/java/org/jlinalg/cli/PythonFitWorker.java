/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

final class PythonFitWorker {
    private PythonFitWorker() {}

    static void run(String python, String resource, String distribution, String version, String scriptName,
                    List<String> args, Path dir, List<String> products, boolean saveLog,
                    Map<String,Object> manifest, List<String> warnings) throws IOException, InterruptedException {
        Path work = Files.createDirectory(dir.resolve("python-worker"));
        try {
            Path script = work.resolve(scriptName);
            try (var source = PythonFitWorker.class.getResourceAsStream("/org/jlinalg/" + resource + "/" + scriptName)) {
                if (source == null) throw new IOException("Missing " + distribution + " worker. Rebuild the packaged CLI");
                Files.copy(source, script);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(script));
            Process child;
            try {
                var command = new ArrayList<>(List.of(FollowupSupport.executable(python), "-B", script.toAbsolutePath().toString()));
                command.addAll(args);
                child = new ProcessBuilder(command)
                        .directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(work.resolve("original.log").toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch the selected Python interpreter. "
                        + "Pass --python with " + distribution + "==" + version + " installed");
            }
            int code;
            try {
                code = child.waitFor();
            } catch (InterruptedException ex) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                throw ex;
            }
            manifest.put("worker_exit_code", code);
            if (code != 0) {
                Path message = work.resolve("problem.txt");
                String detail = Files.isRegularFile(message) ? Files.readString(message).strip()
                        : distribution + " worker exited with code " + code + ". Check the interpreter and input";
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException(detail);
            }
            for (String product : products) {
                if (!Files.isRegularFile(work.resolve(product))) throw new IOException("Original worker omitted " + product);
                Files.move(work.resolve(product), dir.resolve(product));
            }
            if (saveLog) Files.move(work.resolve("original.log"), dir.resolve("progress.log"));
            warnings.addAll(Files.readAllLines(work.resolve("warnings.txt")));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }
}
