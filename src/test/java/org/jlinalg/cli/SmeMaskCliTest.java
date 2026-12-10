/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SmeMaskCliTest {
    @TempDir Path dir;

    private Path file(String name, String content) throws Exception {
        return Files.writeString(dir.resolve(name), content);
    }

    private int run(String output, String... options) throws Exception {
        Path bim = file("panel.bim", "1 a 0 1 A G\n1 b 0 2 A G\n1 c 0 3 A G\n2 d 0 2 A G\n2 e 0 7 A G\n");
        var args = new ArrayList<>(List.of("--bim", bim.toString(), "--out", dir.resolve(output).toString()));
        args.addAll(List.of(options));
        var sink = new PrintStream(new ByteArrayOutputStream());
        return SmeMaskCli.run(args.toArray(String[]::new), sink, sink);
    }

    @Test void unionsAnnotationsAndUsesHalfOpenBlocksInBimOrder() throws Exception {
        var annotation = file("annotation", "2 1 2\n1 0 2\n1 1 3\n");
        var blocks = file("blocks", "1 0 2\n1 2 3\n");
        var ids = file("focals", "e\nc\na\n");
        assertEquals(0, run("result", "--include-bed", annotation.toString(), "--ld-blocks", blocks.toString(), "--variants", ids.toString()));
        try (var h = new HdfFile(dir.resolve("result/mask.h5").toFile())) {
            assertArrayEquals(new int[]{0,1,2,3}, (int[])h.getDatasetByPath("/gxg/0").getData());
            assertArrayEquals(new int[]{0,1}, (int[])h.getDatasetByPath("/ld/0").getData());
            assertArrayEquals(new int[]{2}, (int[])h.getDatasetByPath("/ld/2").getData());
            assertArrayEquals(new int[]{4}, (int[])h.getDatasetByPath("/ld/4").getData());
        }
        assertEquals(List.of("a\t0\t4\t2\t2\t2","c\t2\t4\t1\t1\t3","e\t4\t4\t1\t0\t4"),
                Files.readAllLines(dir.resolve("result/focal-counts.tsv")).subList(1,4));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("1 focal marker"));
    }

    @Test void supportsAnLdOnlyMaskAndFunctionalIdLists() throws Exception {
        var blocks = file("blocks", "1 0 2\n");
        assertEquals(0, run("ldonly", "--ld-blocks", blocks.toString()));
        try (var h = new HdfFile(dir.resolve("ldonly/mask.h5").toFile())) {
            assertEquals(Set.of("ld"), h.getChildren().keySet());
            assertArrayEquals(new int[]{0,1}, (int[])h.getDatasetByPath("/ld/1").getData());
        }
        var included = file("included", "e\na\nb\n");
        assertEquals(0, run("idmask", "--include-variants", included.toString()));
        try (var h = new HdfFile(dir.resolve("idmask/mask.h5").toFile())) {
            assertArrayEquals(new int[]{0,1,4}, (int[])h.getDatasetByPath("/gxg/3").getData());
            assertArrayEquals(new int[]{3}, (int[])h.getDatasetByPath("/ld/3").getData());
        }
    }

    @Test void invalidRegionsAndEmptyPartnerSetsPublishActionableErrorsOnly() throws Exception {
        var overlapping = file("overlap", "1 0 2\n1 1 3\n");
        assertEquals(2, run("overlap-error", "--ld-blocks", overlapping.toString()));
        assertTrue(Files.readString(dir.resolve("overlap-error/WARNINGS.md")).contains("Overlapping LD blocks"));
        assertFalse(Files.exists(dir.resolve("overlap-error/mask.h5")));
        var single = file("single", "a\n");
        assertEquals(2, run("empty", "--include-variants", single.toString()));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("No interaction partners remain for a"));
        assertFalse(Files.exists(dir.resolve("empty/focal-counts.tsv")));
        assertFalse(Files.exists(dir.resolve("empty/mask.h5")));
    }

    @Test void rejectsUnknownAndRepeatedNames() throws Exception {
        var ids = file("badnames", "a\nz\n");
        assertEquals(2, run("unknown", "--include-variants", ids.toString()));
        assertTrue(Files.readString(dir.resolve("unknown/WARNINGS.md")).contains("Unknown BIM marker 'z'"));
        file("badnames", "b\nb\n");
        assertEquals(2, run("duplicate", "--include-variants", ids.toString()));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("Duplicate marker 'b'"));
    }
}
