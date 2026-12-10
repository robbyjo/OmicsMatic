/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class RTrackLiftCatalogCliTest {
    @TempDir Path directory;
    private final ByteArrayOutputStream text=new ByteArrayOutputStream();

    private int run(String... args) {
        var stream=new PrintStream(text);
        return RTrackLiftCli.run(args,stream,stream);
    }

    @Test void exposesAssemblyDirectionAndValidatesCommandNames() {
        assertEquals(0,run("catalog-original","--help","--no-log","--no-config"));
        assertTrue(text.toString().contains("GRCh38 to hg19"));
        assertEquals(2,run("not-a-workflow"));
        assertTrue(text.toString().contains("FAIL2"));
    }

    @Test void missingCatalogInputSkipsWithoutPartialMappings() throws Exception {
        Path out=directory.resolve("out");
        assertEquals(3,run("catalog-original","--catalog-rds",directory.resolve("absent.rds").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("absent.rds"));
        assertFalse(Files.exists(out.resolve("catalog-hg19.rds")));
    }

    @Test void absentInterpreterNamesTheRecoveryAndPreservesExistingOutputs() throws Exception {
        Path out=directory.resolve("out");
        assertEquals(3,run("catalog-original","--rscript",directory.resolve("absent-R").toString(),"--out",out.toString()));
        String message=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(message.contains("liftOver 1.26.0"));
        assertFalse(Files.exists(out.resolve("ranges.tsv")));
        assertEquals(2,run("catalog-original","--out",out.toString()));
        assertEquals(message,Files.readString(out.resolve("WARNINGS.md")));
    }
}
