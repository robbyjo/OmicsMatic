/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import static org.junit.jupiter.api.Assertions.*;

class PublishedLiteratureToolsTest {
    @TempDir Path tmp;

    private static String invoke(int exit, String... args) {
        var buffer = new ByteArrayOutputStream();
        var sink = new PrintStream(buffer);
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--no-log", "--no-config"));
        assertEquals(exit,JLinAlgCli.run(command.toArray(String[]::new),sink,sink),buffer::toString);
        return buffer.toString();
    }

    @ParameterizedTest
    @CsvSource({"flye,inspect,assemble-original", "pilon,changes,polish-original",
            "centrimo,enrich-sites,analyze-original", "gtdbtk,summarize,classify-original",
            "winnowmap,support,align-original"})
    void dispatch(String command, String nativeMode, String wrapper) {
        var message = invoke(0,command,"--help");
        assertTrue(message.contains(wrapper),message);
        assertTrue(message.contains(nativeMode),message);
        invoke(2,command,"unknown");
    }

    @ParameterizedTest
    @CsvSource({"flye,flye inspect", "pilon,pilon changes", "centrimo,centrimo enrich-sites",
            "gtdb-tk,gtdbtk summarize", "winnowmap,winnowmap support"})
    void datedPublication(String label,String operation) throws IOException {
        for (String version : List.of("20261215","20261220","20261221","20261223","20261224")) {
            Path folder = tmp.resolve(version);
            invoke(0,"omics-catalog","search","--snapshot",version,"--id",label,"--out",folder.toString());
            String row = Files.readAllLines(folder.resolve("tools.tsv")).get(1);
            if (version.equals("20261215")) {
                assertTrue(row.contains("\tpending publication\t"),row);
            } else {
                assertTrue(row.contains("\tpublished\thttps://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/"),row);
                assertTrue(row.contains(operation),row);
            }
        }
    }

    @Test
    void defaultSearchMatchesDecember24Tables() throws IOException {
        Path standard = tmp.resolve("default"), dated = tmp.resolve("20261224");
        invoke(0,"omics-catalog","search","--out",standard.toString());
        invoke(0,"omics-catalog","search","--snapshot","20261224","--out",dated.toString());
        for (String file : List.of("summary.tsv","papers.tsv","observations.tsv","tools.tsv","skipped.tsv"))
            assertEquals(-1L, Files.mismatch(standard.resolve(file),dated.resolve(file)),file);
    }
}
