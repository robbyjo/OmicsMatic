/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MapsCliTest {
    @TempDir Path temp;

    @Test void existingResultsSurviveRetry() throws IOException {
        Path out=Files.createDirectory(temp.resolve("result"));
        Path previous=Files.writeString(out.resolve("peaks.tsv"),"previous\n");
        var err=new ByteArrayOutputStream();
        assertEquals(2,MapsCli.run(new String[]{"format-peaks","--peaks","missing","--bin-size","2000",
                "--out",out.toString()},System.out,new PrintStream(err)));
        assertTrue(err.toString().contains("Output already exists"));
        assertEquals("previous\n",Files.readString(previous));
        assertEquals(1,Objects.requireNonNull(out.toFile().list()).length);
    }

    @Test void invalidDatasetCannotCreateNeighboringScientificOutputs() throws IOException {
        Path out=temp.resolve("out");
        var err=new ByteArrayOutputStream();
        assertEquals(2,MapsCli.run(new String[]{"prepare-original","--dataset","../outside","--bin-size","2000",
                "--autosomes","1","--out",out.toString()},System.out,new PrintStream(err)));
        assertTrue(err.toString().contains("--dataset"));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(temp.resolve("outside")));
        assertFalse(Files.exists(out.resolve("products")));
    }
}
