/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetaboAnalystCliTest {
    @TempDir Path dir;
    @Test void keepsLiteralPublishedThresholdsAndDoesNotPublishPartialTables() throws Exception {
        Path input=dir.resolve("table"), output=dir.resolve("out");
        Files.writeString(input,"feature\tfc\tlog2_fc\tp\nSNAA\t0.0925\t-3.43\t0.05\n");
        assertEquals(0,MetaboAnalystCli.run(new String[]{"--method","published","--input",input.toString(),"--out",output.toString()},System.out,System.err));
        assertTrue(Files.readString(output.resolve("results/published.tsv")).contains("\tfalse\ttrue"));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        Files.writeString(input,"invalid\t1\t0\t0.5\n",StandardOpenOption.APPEND);
        Files.writeString(input,"SNAA\t1\t0\t0.01\n",StandardOpenOption.APPEND);
        Path failure=dir.resolve("failure");
        assertEquals(2,MetaboAnalystCli.run(new String[]{"--method","published","--input",input.toString(),"--out",failure.toString()},System.out,System.err));
        assertFalse(Files.exists(failure.resolve("results")));
        assertTrue(Files.readString(failure.resolve("WARNINGS.md")).contains("duplicate"));
    }
}
