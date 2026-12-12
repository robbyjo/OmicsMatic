/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;

final class NumpyOriginal {
    private NumpyOriginal() {}

    static void run(String python, String version, Path input, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException, InterruptedException {
        worker(python, version, "polyfit.py", List.of(input.toAbsolutePath().toString(), version), dir,
                List.of("fits.tsv", "runtime.json"), manifest, warnings);
    }

    static void worker(String python, String version, String scriptName, List<String> args, Path dir,
                       List<String> products, Map<String,Object> manifest, List<String> warnings)
            throws IOException, InterruptedException {
        PythonFitWorker.run(python, "numpy", "numpy", version, scriptName, args, dir, products,
                false, manifest, warnings);
    }
}
