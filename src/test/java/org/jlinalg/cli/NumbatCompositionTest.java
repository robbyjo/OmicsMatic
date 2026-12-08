/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class NumbatCompositionTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private List<String> run(String data) throws Exception {
        Path input = Files.writeString(dir.resolve("source.tsv"), data);
        NumbatComposition.run(Map.of("input", input.toString()), dir, new LinkedHashMap<>(), warnings);
        return Files.readAllLines(dir.resolve("composition.tsv"));
    }

    @Test void rawCellsIncludeOtherInGroupDenominator() throws Exception {
        var rows = run("embedding\tcluster\tcell\tclone\n" +
                "all\tA\tx\t1\nall\tA\ty\t2\nall\tA\tz\t.\nall\tA\tw\tother\n" +
                "focused\tA\tx\tNormal\nfocused\tA\ty\tAberrant\nall\tNA\tu\t2\n");
        assertEquals(List.of("all\tA\t1\t1\t2\t4\t0.25\t0.25\t0.5\tcomplete",
                "focused\tA\t1\t1\t0\t2\t0.5\t0.5\t0.0\tcomplete"), rows.subList(1,3));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("lacked a cluster")));
    }

    @Test void aggregateUnknownAndZeroRemainDistinct() throws Exception {
        var rows = run("cluster\tnormal\taberrant\tother\tembedding\na\t10\t3\tNA\tall\n" +
                "b\t0\t0\t0\tall\nc\t3\t2\t5\tall\n");
        assertEquals("all\ta\t10\t3\tNA\tNA\tNA\tNA\tNA\tincomplete", rows.get(1));
        assertEquals("all\tb\t0\t0\t0\t0\tNA\tNA\tNA\tempty", rows.get(2));
        assertEquals("all\tc\t3\t2\t5\t10\t0.3\t0.2\t0.5\tcomplete", rows.get(3));
    }

    @Test void ambiguousAndInvalidInputsFail() {
        String raw = "embedding\tcluster\tcell\tclone\n";
        String counts = "embedding\tcluster\tnormal\taberrant\tother\n";
        assertThrows(IOException.class, () -> run(raw + "all\ta\tc1\t1\nall\tb\tc1\t2\n"));
        assertThrows(IOException.class, () -> run(raw + "all\ta\tc1\t3\n"));
        assertThrows(IOException.class, () -> run(counts + "all\ta\t1\t0\t0\nall\ta\t0\t2\t0\n"));
        assertThrows(IOException.class, () -> run(counts + "all\ta\t0\t-1\t0\n"));
    }
}
