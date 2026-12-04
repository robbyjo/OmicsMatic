/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import static org.junit.jupiter.api.Assertions.*;

class RmatsFitCliTest {
    @TempDir Path root;
    @Test void missingSoftwarePublishesActionableSkip() throws Exception {
        Path out=root.resolve("out");
        assertEquals(3,RmatsFitCli.run(new String[]{"--method","fit","--runtime",root.resolve("missing").toString(),
            "--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Install rMATS 4.1.2"));
        assertFalse(Files.exists(out.resolve("selected")));
    }
    @Test void incompleteAndDuplicateTableSetsFail() throws Exception {
        Path table=Files.writeString(root.resolve("table"),"header\n");
        Path sheet=root.resolve("tables.tsv");
        String first="event\tmode\tpath\nSE\tJC\t"+table+"\n";
        Files.writeString(sheet,first);
        assertThrows(java.io.IOException.class,()->RmatsEventTables.manifest(sheet));
        Files.writeString(sheet,first+"SE\tJCEC\t"+table+"\n");
        assertThrows(java.io.IOException.class,()->RmatsEventTables.manifest(sheet));
    }
}
