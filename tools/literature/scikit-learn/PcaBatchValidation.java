/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;

/** Call the normal packaged CLI once per deposited P234 cluster, using one JVM. */
public final class PcaBatchValidation {
    private PcaBatchValidation() {}

    public static void main(String[] args) throws Exception {
        if (args.length != 2) throw new IllegalArgumentException("Provide index.tsv and a new output directory");
        Path index = Path.of(args[0]).toRealPath();
        Path inputRoot = index.getParent();
        Path output = Files.createDirectory(Path.of(args[1]));
        var panels = new HashSet<String>();
        try (var reader = Files.newBufferedReader(index);
             var results = Files.newBufferedWriter(output.resolve("runs.tsv"))) {
            if (!"panel\tmatrix\tdeposited\tcluster_id\tsamples\tgenes".equals(reader.readLine())) {
                throw new IllegalArgumentException("Unrecognized input index");
            }
            results.write("panel\tsamples\tgenes\texit_code\n");
            String line;
            while ((line = reader.readLine()) != null) {
                var fields = line.split("\\t", -1);
                if (fields.length != 6 || !fields[0].matches("cluster-[0-9]+") || !panels.add(fields[0])) {
                    throw new IllegalArgumentException("Unexpected or duplicate cluster record");
                }
                Path matrix = inputRoot.resolve(fields[1]).toRealPath();
                if (!matrix.startsWith(inputRoot)) throw new IllegalArgumentException("Matrix outside study directory");
                int code = JLinAlgCli.run(new String[]{"sklearn", "pca", "--matrix", matrix.toString(),
                        "--reference-version", "1.3.2", "--out", output.resolve(fields[0]).toString(),
                        "--no-config", "--no-log"}, System.out, System.err);
                results.write(fields[0] + "\t" + fields[4] + "\t" + fields[5] + "\t" + code + "\n");
                results.flush();
                if (code != 0) throw new IllegalStateException("PCA failure for " + fields[0] + " (exit " + code + ")");
            }
        }
        System.out.println("Completed " + panels.size() + " cluster runs.");
    }
}
