/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ViperActivityOriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String op, String... options) {
        try (var stream = new PrintStream(messages)) {
            return ViperActivityOriginal.run(op, options, stream, stream);
        }
    }

    private String[] scoreArgs(String dest, String... extra) throws IOException {
        Path data = root.resolve("expression.tsv"), reg = root.resolve("edges.tsv");
        Files.writeString(data, "gene\ts1\ns1-gene\t2\n");
        Files.writeString(reg, "network\tregulator\ttarget\ttfmode\tlikelihood\nn\tr\ts1-gene\t1\t1\n");
        List<String> args = new ArrayList<>(List.of("--expression", data.toString(), "--regulon", reg.toString(),
                "--rscript", root.resolve("no-R-here").toString(), "--out", root.resolve(dest).toString()));
        args.addAll(List.of(extra));
        return args.toArray(String[]::new);
    }

    @Test void helpDescribesAllPublicRoutesAndOwnedDriver() {
        for (String op : List.of("area-original", "viper-original", "meta-original", "ttest-original"))
            assertEquals(0, run(op, "--help"));
        assertTrue(messages.toString().contains("--library"));
        assertNotNull(ViperActivityOriginal.class.getResource("/org/jlinalg/cli/viper-activity-original.R"));
    }

    @Test void missingRSkipsAndGivesRecoveryWithoutPartialResults() throws Exception {
        assertEquals(3, run("area-original", scoreArgs("missing-R")));
        Path output = root.resolve("missing-R");
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("authorized installation"));
        assertFalse(Files.exists(output.resolve("activity.tsv")));
        assertFalse(Files.exists(output.resolve("enrichment.tsv")));
    }

    @Test void invalidReleaseFailsBeforeAnRProcessCanRun() throws Exception {
        assertEquals(2, run("viper-original", scoreArgs("bad-version", "--release", "latest")));
        assertTrue(Files.readString(root.resolve("bad-version/WARNINGS.md")).contains("exact --release"));
    }

    @Test void rejectsOptionsFromOtherOperationsAndMalformedMetaWeights() throws Exception {
        assertEquals(2, run("area-original", scoreArgs("wrong-option", "--groups", "groups.tsv")));
        assertEquals(2, run("meta-original", scoreArgs("bad-weights", "--mvws", "NaN")));
        assertTrue(Files.readString(root.resolve("bad-weights/WARNINGS.md")).contains("finite --mvws"));
    }

    @Test void twoGroupTestRequiresDifferentLabels() throws Exception {
        Path expression = root.resolve("x.tsv"), groups = root.resolve("groups.tsv");
        Files.writeString(expression, "gene\ts1\ng\t1\n");
        Files.writeString(groups, "sample\tgroup\ns1\ta\n");
        Path out = root.resolve("bad-groups");
        assertEquals(2, run("ttest-original", "--expression", expression.toString(), "--groups", groups.toString(),
                "--group1", "a", "--group2", "a", "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("distinct group"));
        assertFalse(Files.exists(out.resolve("signature.tsv")));
    }
}
