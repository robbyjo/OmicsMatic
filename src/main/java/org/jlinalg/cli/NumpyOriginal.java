/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

final class NumpyOriginal {
    private NumpyOriginal() {}

    static void run(String python, String version, Path input, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException, InterruptedException {
        Path work = Files.createDirectory(dir.resolve("numpy-worker"));
        try {
            Path script = work.resolve("polyfit.py");
            try (var source = NumpyOriginal.class.getResourceAsStream("/org/jlinalg/numpy/polyfit.py")) {
                if (source == null) throw new IOException("Missing original NumPy worker. Rebuild the packaged CLI");
                Files.copy(source, script);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(script));
            Process child;
            try {
                child = new ProcessBuilder(FollowupSupport.executable(python), "-B", script.toAbsolutePath().toString(),
                        input.toAbsolutePath().toString(), version)
                        .directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(work.resolve("original.log").toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot launch the selected Python interpreter. "
                        + "Pass --python with numpy==" + version + " installed");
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
                        : "Original NumPy worker exited with code " + code + ". Check the interpreter and input";
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException(detail);
            }
            for (String product : List.of("fits.tsv", "runtime.json")) {
                if (!Files.isRegularFile(work.resolve(product))) throw new IOException("Original worker omitted " + product);
                Files.move(work.resolve(product), dir.resolve(product));
            }
            warnings.addAll(Files.readAllLines(work.resolve("warnings.txt")));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }
}
