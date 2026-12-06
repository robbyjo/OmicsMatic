/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GgtreeOriginalTest {
    @TempDir Path dir;
    private int invoke(String... extra) throws Exception {
        Path tree=dir.resolve("tree.nwk");
        Files.writeString(tree,"(A:1,(B:2,C:3):4);\n");
        var args=new ArrayList<>(List.of("render-original","--tree",tree.toString(),
            "--out",dir.resolve("result").toString()));
        args.addAll(List.of(extra));
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return GgtreeCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    @Test void unknownLayoutFailsWithDiagnostics() throws Exception {
        assertEquals(2,invoke("--layout","unknown"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Unknown --layout"));
        assertFalse(Files.exists(dir.resolve("result/tree.pdf")));
    }
    @Test void missingRuntimeIsActionable() throws Exception {
        assertEquals(3,invoke("--rscript",dir.resolve("absent-R").toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("3.2.1"));
    }
    @Test void fanAngleNeedsFan() throws Exception {
        assertEquals(2,invoke("--layout","rectangular","--open-angle","15"));
    }
    @Test void heatmapWidthNeedsHeatmap() throws Exception {
        assertEquals(2,invoke("--width","2"));
    }
    @Test void occupiedDestinationIsPreserved() throws Exception {
        Path existing=dir.resolve("result");
        Files.createDirectory(existing);
        Files.writeString(existing.resolve("keep"),"original");
        assertEquals(2,invoke());
        assertEquals("original",Files.readString(existing.resolve("keep")));
    }
}
