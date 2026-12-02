/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BayesSpaceCliTest {
    @TempDir Path root;

    int run(String profile, String content, String... extra) throws Exception {
        Path input = root.resolve("input.tsv");
        Files.writeString(input, content);
        var opts = new ArrayList<>(List.of("--profile", profile, "--input", input.toString(), "--out", root.resolve("out").toString()));
        opts.addAll(List.of(extra));
        return BayesSpaceCli.run(opts.toArray(String[]::new), System.out, System.err);
    }

    @Test void weightsSamplesEquallyAndOmitsMissingScoresAtEachStage() throws Exception {
        String rows = "module\tbarcode\tsample\tcluster\tPC1\nM\ta\tS1\t09\t2\nM\tb\tS1\t09\t4\nM\ta\tS2\t09\t11\nM\tc\tS3\t09\tNA\nM\td\tS3\t04\tNaN\n";
        assertEquals(0, run("module-means",rows));
        String means = Files.readString(root.resolve("out/results/cluster-means.tsv"));
        assertTrue(means.contains("M\t09\t3\t2\t7.0"));
        assertTrue(means.contains("M\t04\t1\t0\tNaN"));
    }

    @Test void repeatedBarcodeFailsWithoutPartialResults() throws Exception {
        assertEquals(2, run("module-means","module\tbarcode\tsample\tcluster\tPC1\nM\tb\tS\t1\t3\nM\tb\tS\t2\t1\n"));
        assertFalse(Files.exists(root.resolve("out/results")));
    }

    @Test void absentRuntimeSkipsWithRecoveryAction() throws Exception {
        assertEquals(3, run("subspot-script", "x", "--rscript", root.resolve("missing").toString()));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Install BayesSpace 1.5.1"));
        assertFalse(Files.exists(root.resolve("out/results")));
    }

    @Test void profileSpecificOptionsAreValidated() throws Exception {
        assertEquals(2, run("joint-human", "x", "--marker-panel", "29"));
    }
}
