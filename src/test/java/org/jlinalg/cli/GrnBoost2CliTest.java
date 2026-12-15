/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GrnBoost2CliTest {
    @TempDir Path temp;

    private int run(String... options) {
        var args = new ArrayList<>(List.of("grnboost2", "infer", "--no-log", "--out", temp.resolve("out").toString()));
        args.addAll(List.of(options));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    @Test void absentPythonWritesActionableSkipWithoutPartialEdges() throws IOException {
        Path expression = Files.writeString(temp.resolve("expression.tsv"), "TF\tY\n1\t2\n2\t4\n");
        assertEquals(3, run("--expression", expression.toString(), "--python", temp.resolve("absent-python").toString()));
        Path out = temp.resolve("out");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--python"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(out.resolve("adjacencies.tsv")));
    }

    @Test void missingTfFileSkipsAndNamesRequiredFile() throws IOException {
        Path expression = Files.writeString(temp.resolve("expression.tsv"), "TF\tY\n1\t2\n");
        assertEquals(3, run("--expression", expression.toString(), "--tf-names", temp.resolve("lost.txt").toString()));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("lost.txt"));
    }

    @Test void invalidSeedFailsBeforeReadingData() throws IOException {
        assertEquals(2, run("--expression", "x", "--seed", "4294967296"));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--seed"));
    }

    @Test void conflictingMatrixLayoutsFailBeforeReadingData() throws IOException {
        assertEquals(2, run("--expression", "x", "--cell-id-column", "id", "--matrix-genes", "genes"));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--matrix-genes"));
    }

    @Test void outputValidationChecksOrderCountAndPositiveNonselfEdges() throws IOException {
        String header = "TF\ttarget\timportance\n";
        Path edges = temp.resolve("adjacencies.tsv");
        Files.writeString(temp.resolve("runtime.json"), "{\"edge_count\":2,\"warnings\":[\"example\"]}");
        var warnings = new ArrayList<String>();
        Files.writeString(edges, header + " A\tA\t5\n\"TF_B\tC\t1\n");
        GrnBoost2Original.verifyResult(temp, Map.of("limit", "2"), warnings);
        assertEquals(List.of("example"), warnings);
        for (String rows : List.of("A\tB\t1\nA\tC\t2\n", "A\tA\t2\nA\tC\t1\n", "A\tB\t2\nA\tC\t0\n",
                "A\tB\t2\nA\tC\tNaN\n", "A\tB\t2\n")) {
            Files.writeString(edges, header + rows);
            assertThrows(IOException.class, () -> GrnBoost2Original.verifyResult(temp, Map.of(), new ArrayList<>()));
        }
    }

    @Test void emptySourceResultIsReportedToTheUser() throws IOException {
        Files.writeString(temp.resolve("adjacencies.tsv"), "TF\ttarget\timportance\n");
        Files.writeString(temp.resolve("runtime.json"), "{\"edge_count\":0,\"warnings\":[]}");
        var warnings = new ArrayList<String>();
        GrnBoost2Original.verifyResult(temp, Map.of(), warnings);
        assertTrue(warnings.get(0).contains("no positive edges"));
    }
}
