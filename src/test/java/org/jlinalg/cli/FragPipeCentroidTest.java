/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FragPipeCentroidTest {
    @TempDir Path temp;

    int run(Path source, String name) {
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            return FragPipeCentroid.run(new String[]{"--input",source.toString(),"--out",temp.resolve(name).toString(),
                    "--fragpipe-dir",temp.toString()},log,log);
        }
    }

    @Test void missingOriginalRuntimeSkipsWithAnAction() throws Exception {
        Path file = Files.writeString(temp.resolve("x.mzML"), "<mzML/>");
        assertEquals(3, run(file,"skip"));
        assertTrue(Files.readString(temp.resolve("skip/WARNINGS.md")).contains("--fragpipe-dir"));
        assertFalse(Files.exists(temp.resolve("skip/centroid.tsv")));
    }

    @Test void fileFormatsTheOriginalTreatsAsAutomaticPassAreRejected() throws Exception {
        Path raw = Files.writeString(temp.resolve("x.raw"), "data");
        assertEquals(2, run(raw,"raw"));
        assertTrue(Files.readString(temp.resolve("raw/WARNINGS.md")).contains("uncompressed .mzML or .mzXML"));
        assertFalse(Files.exists(temp.resolve("raw/centroid.tsv")));
    }

    @Test void rejectsWrongOriginalJarBeforeRunningCode() throws Exception {
        Files.createDirectories(temp.resolve("lib"));
        Files.writeString(temp.resolve("lib/fragpipe-24.0.jar"), "not a jar");
        Path mz = Files.writeString(temp.resolve("files.mzXML"), "<mzXML/>");
        assertEquals(2, run(mz,"wrong"));
        assertTrue(Files.readString(temp.resolve("wrong/WARNINGS.md")).contains("unmodified"));
        assertFalse(Files.exists(temp.resolve("wrong/centroid.tsv")));
    }
}
