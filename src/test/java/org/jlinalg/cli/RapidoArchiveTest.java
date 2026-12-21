/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class RapidoArchiveTest {
    @TempDir Path tmp;
    private final Map<String,Object> manifest = new HashMap<>();

    private void run(Map<String,String> opts) throws Exception {
        RapidoArchive.run(opts,tmp,manifest,new ArrayList<>());
    }

    @Test void requiresExactAssemblyLabelBeforeLookingForR() {
        for (String build : new String[]{"19","GRCh37","HG38","hg18","hg19/../hg38"}) {
            var err = assertThrows(IOException.class,()->run(Map.of("build",build)));
            assertTrue(err.getMessage().contains("--build"));
        }
        assertThrows(IllegalArgumentException.class,()->run(Map.of("archive","file")));
        assertThrows(IllegalArgumentException.class,()->run(Map.of("build","hg19")));
    }

    @Test void rejectsInvalidTimeoutOrEmptyRscript() {
        for (String seconds : new String[]{"0","-1","1.5","2147483648"})
            assertThrows(IllegalArgumentException.class,()->run(Map.of("build","hg38","timeout",seconds)));
        assertThrows(IllegalArgumentException.class,()->run(Map.of("build","hg19","rscript"," ")));
    }

    @Test void archiveNameCannotBypassContentPin() throws IOException {
        for (String version : new String[]{"2.3.0","2.3.2"}) {
            var file = Files.writeString(tmp.resolve("RapidoPGS_"+version+".tar.gz"),"not the pinned source");
            for (String build : new String[]{"hg19","hg38"}) {
                var opts = Map.of("build",build,"archive",file.toString(),
                        "rscript",tmp.resolve("no such Rscript").toString());
                var ex = assertThrows(IOException.class,()->run(opts));
                assertFalse(ex instanceof VariantScoreAnalysis.Unavailable);
                assertTrue(ex.getMessage().contains("SHA-256"));
                assertTrue(manifest.isEmpty());
            }
        }
        try (var files=Files.list(tmp)) {
            assertEquals(2,files.count(),"No extraction directory or result expected");
        }
    }

    private String status(Path input, int code) throws IOException {
        Path output = tmp.resolve("out");
        var opts=Map.of("build","hg19","archive",input.toString(),"out",output.toString());
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer)) {
            assertEquals(code, VariantScoreAnalysis.execute("rapidopgs","blocks",opts,stream,stream,
                    (dir,m,w)->RapidoArchive.run(opts,dir,m,w)));
        }
        assertFalse(Files.exists(output.resolve("blocks.tsv")));
        assertFalse(Files.exists(output.resolve("work")));
        String warning = Files.readString(output.resolve("WARNINGS.md"));
        assertTrue(warning.contains(code==3 ? "SKIP3" : "FAIL2"));
        assertTrue(buffer.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
        return warning;
    }

    @Test void missingArchiveIsAnActionableSkip() throws IOException {
        assertTrue(status(tmp.resolve("absent.tar.gz"),3).contains("absent.tar.gz"));
    }

    @Test void invalidArchiveIsAFailure() throws IOException {
        assertTrue(status(Files.writeString(tmp.resolve("bad.tar.gz"),"bad"),2).contains("CRAN"));
    }
}
