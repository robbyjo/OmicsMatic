/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CentrimoCliTest {
    @TempDir Path dir;
    int run(List<String> options) {
        var args = new ArrayList<>(List.of("analyze-original","--out",dir.resolve("out").toString()));
        args.addAll(options);
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return CentrimoCli.run(args.toArray(String[]::new),stream,stream);
        }
    }

    @Test void missingInputGivesRestoreAction() throws Exception {
        Path motif = dir.resolve("input.meme");
        Files.writeString(motif,"MEME version 5\n");
        assertEquals(3,run(List.of("--motifs",motif.toString(),"--sequences",dir.resolve("missing.fa").toString())));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("--sequences"));
        assertFalse(Files.exists(dir.resolve("out/centrimo.tsv")));
    }

    @Test void missingRuntimeSkips() throws Exception {
        Path input = dir.resolve("input");
        Files.writeString(input,"unused because executable is absent\n");
        assertEquals(3,run(List.of("--sequences",input.toString(),"--motifs",input.toString(),"--exe",dir.resolve("missing.exe").toString())));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("MEME Suite 5.5.9"));
    }

    @Test void flagsMapToStockAndRejectInvalidSettings() throws Exception {
        var flags = CentrimoCli.flags(Map.of("local","true","ethresh","0.5","sequence-length","200","min-region","2","max-region","8","norc","false"));
        assertTrue(flags.containsAll(List.of("--local","--ethresh","0.5","--seqlen","200","--minreg","2","--maxreg","8")));
        assertFalse(flags.contains("--norc"));
        assertThrows(IOException.class,()->CentrimoCli.flags(Map.of("score","NaN")));
        assertThrows(IOException.class,()->CentrimoCli.flags(Map.of("local","on")));
        assertThrows(IOException.class,()->CentrimoCli.flags(Map.of("min-region","8","max-region","2")));
    }

    void blankReport() throws Exception {
        Files.writeString(dir.resolve("centrimo.tsv"),"db_index\tmotif_id\tE-value\tadj_p-value\tbin_width\ttotal_sites\tmult_tests\n");
        Files.writeString(dir.resolve("site_counts.txt"),"");
        Files.writeString(dir.resolve("centrimo.html"),"<html><script>var data = {\"program\":\"CentriMo\",\"version\":\"5.5.9\",\"tested\":3,\"seqlen\":200,\"sequence_db\":{\"count\":2,\"skipped\":1},\"motifs\":[]};</script></html>\n");
    }

    @Test void completedEmptyReportKeepsThresholdAndLengthWarnings() throws Exception {
        blankReport();
        var manifest = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        CentrimoReport.check(dir,false,manifest,warnings);
        assertEquals(0,manifest.get("reported_motifs"));
        assertEquals(3,manifest.get("tested_motifs"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("No motif")));
        assertTrue(warnings.stream().anyMatch(s->s.contains("skipped 1")));
    }

    @Test void incompleteOrContradictoryOriginalFamiliesFail() throws Exception {
        blankReport();
        Files.writeString(dir.resolve("site_counts.txt"),"DB 0 MOTIF\tX\tlabel\n0.0\t1\n");
        assertThrows(IOException.class,()->CentrimoReport.check(dir,false,new HashMap<>(),new ArrayList<>()));
        Files.writeString(dir.resolve("centrimo.html"),"<html>Template</html>");
        assertThrows(IOException.class,()->CentrimoReport.check(dir,false,new HashMap<>(),new ArrayList<>()));
    }
}
