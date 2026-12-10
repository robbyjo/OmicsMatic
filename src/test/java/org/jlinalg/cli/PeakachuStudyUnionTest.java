/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PeakachuStudyUnionTest {
    @TempDir Path root;

    private int run(String manifest, String out) throws Exception {
        Path inputs = root.resolve(out + ".tsv");
        Files.writeString(inputs, "platform\tbedpe\n" + manifest);
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            return PeakachuStudyUnion.run(new String[]{"--manifest", inputs.toString(),
                    "--out", root.resolve(out).toString()}, stream, stream);
        }
    }

    @Test void preservesSourceOrderReusedEvidenceAndWithinSourceMultiplicity() throws Exception {
        Files.writeString(root.resolve("a"), """
                chr1 0 2 chr1 10000 10002
                chr1 0 2 chr1 10000 10002
                chr1 4000 4002 chr1 14000 14002
                chrM 0 2 chrM 10000 10002
                """);
        Files.writeString(root.resolve("b"), "chr1 2000 2002 chr1 12000 12002\textra\n");
        assertEquals(0, run("X\ta\nA\tb\n","ab"));
        assertEquals(List.of("chr1\t0\t2\tchr1\t10000\t10002\tA,X",
                "chr1\t4000\t4002\tchr1\t14000\t14002\tA,X"), Files.readAllLines(root.resolve("ab/union.bedpe")));
        assertEquals(0, run("A\tb\nX\ta\n","ba"));
        assertEquals(List.of("chr1\t2000\t2002\tchr1\t12000\t12002\tA,X"), Files.readAllLines(root.resolve("ba/union.bedpe")));
    }

    @Test void appliesTheInclusiveCapToBothAnchorsAndDeduplicatesPlatformLabels() throws Exception {
        Files.writeString(root.resolve("a"), "chr1 0 1 chr1 100000 100001\n");
        Files.writeString(root.resolve("b"), "chr1 15000 15001 chr1 115000 115001\nchr1 14999 15000 chr1 115001 115002\n");
        assertEquals(0, run("Hi-C\ta\nHi-C\tb\n","capped"));
        assertEquals(List.of("chr1\t0\t1\tchr1\t100000\t100001\tHi-C",
                "chr1\t14999\t15000\tchr1\t115001\t115002\tHi-C"), Files.readAllLines(root.resolve("capped/union.bedpe")));
    }

    @Test void emptyInputsYieldAnEmptyResultAndFailuresGiveAnAction() throws Exception {
        Files.writeString(root.resolve("empty"), "");
        assertEquals(0, run("Hi-C\tempty\n","empty-result"));
        assertEquals(0, Files.size(root.resolve("empty-result/union.bedpe")));
        Files.writeString(root.resolve("trans"), "chr1 0 1 chr2 10 11\n");
        assertEquals(2, run("Hi-C\ttrans\n","invalid"));
        assertFalse(Files.exists(root.resolve("invalid/union.bedpe")));
        assertTrue(Files.readString(root.resolve("invalid/WARNINGS.md")).contains("cis BEDPE"));
        assertEquals(3, run("Hi-C\tunavailable\n","missing"));
        assertTrue(Files.readString(root.resolve("missing/WARNINGS.md")).contains("Restore"));
    }
}
