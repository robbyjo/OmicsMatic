/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;

/** Replay a tab-separated list of ordinary CLI calls in one JVM for validation. */
public final class BridgePrsBatchCheck {
    public static void main(String[] args) throws Exception {
        try (var lines = Files.newBufferedReader(Path.of(args[0]))) {
            for (String line; (line = lines.readLine()) != null;) {
                int status = JLinAlgCli.run(line.split("\\t", -1));
                if (status != 0) throw new IllegalStateException("Exit " + status + " for " + line);
            }
        }
    }
}
