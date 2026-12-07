/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EqtlEnrichmentCliTest {
    @TempDir Path temp;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    final ByteArrayOutputStream error=new ByteArrayOutputStream();

    private int run(String... args) {
        return EqtlEnrichmentCli.run(args,new PrintStream(output),new PrintStream(error));
    }

    private String[] command(Path out,String... extra) throws Exception {
        Path input=temp.resolve("header.tsv");
        Files.writeString(input,"biosample\tGTExTissue\nLCL\tLCL\n");
        var args=new ArrayList<>(List.of("original","--eqtl",input.toString(),"--background",input.toString(),
                "--methods",input.toString(),"--predictions",input.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        return args.toArray(String[]::new);
    }

    @Test void missingDeclaredInputIsDurablySkipped() throws Exception {
        Path out=temp.resolve("absent-input");
        assertEquals(3,run("original","--eqtl",temp.resolve("absent").toString(),"--background","bg",
                "--methods","methods","--predictions","map","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(out.resolve("original")));
    }

    @Test void unavailablePythonLeavesNoTablesOrInputCopies() throws Exception {
        Path out=temp.resolve("skip-python");
        assertEquals(3,run(command(out,"--python",temp.resolve("no-python").toString())));
        assertTrue(error.toString().contains("Cannot launch Python"));
        assertFalse(Files.exists(out.resolve("original-summary.json")));
        assertFalse(Files.exists(out.resolve("workspace")));
    }

    @Test void invalidCoreCountFailsWithoutPublishingAndPreservesExistingDestination() throws Exception {
        Path out=temp.resolve("zero-cores");
        assertEquals(2,run(command(out,"--cores","0")));
        String status=Files.readString(out.resolve("manifest.yaml"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
        assertEquals(2,run(command(out,"--cores","1")));
        assertEquals(status,Files.readString(out.resolve("manifest.yaml")));
    }

    @Test void onlyDocumentedOriginalArgumentsAccepted() throws Exception {
        assertThrows(Exception.class,()->EqtlEnrichmentOriginal.options("run"));
        assertFalse(EqtlEnrichmentOriginal.options("original").contains("configfile"));
        assertEquals(2,run("original","--unrecognized","value"));
        assertFalse(error.toString().isEmpty());
    }

    @Test void publicHelpAndBothOriginalResourcesArePresent() throws Exception {
        assertEquals(0,run("--help"));
        for (String op : List.of("original","benchmark","prepare","metrics"))
            assertTrue(output.toString().contains("eqtl-enrichment "+op),op);
        for (String file : List.of("worker.py","source-blobs.tsv"))
            try (var stream=getClass().getResourceAsStream("/org/jlinalg/eqtlenrichment/"+file)) {
                assertNotNull(stream,file);
                assertTrue(stream.available()>0,file);
            }
    }
}
