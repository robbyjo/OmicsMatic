/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PyCisTopicCliTest {
    @TempDir Path base;
    private record Cmd(int code,String text) { }
    private Cmd run(String... args) {
        var sink=new ByteArrayOutputStream(); var cmd=new ArrayList<>(List.of("pycistopic"));
        cmd.addAll(Arrays.asList(args));
        try (var out=new PrintStream(sink)) {return new Cmd(JLinAlgCli.run(cmd.toArray(String[]::new),out,out),sink.toString());}
    }
    private static Map<String,String> fit() {
        return new HashMap<>(Map.of("matrix","x","regions","r","cells","c","topics","2,4,6","out","results"));
    }
    @Test void normalEntryExposesBothFittingAndThresholdBackends() {
        assertTrue(run("--help").text().contains("pycistopic fit"));assertEquals(0,run("binarize","--help").code());
        assertEquals(0,run("binarize-upstream","--help").code());assertEquals(2,run("unknown").code());
    }
    @Test void honorsCandidateOrderAndExplicitSelectionWithoutImputingASelection() {
        var o=fit();o.put("topics","6,2,4");
        var c=PyCisTopicCli.configuration("fit",o);
        assertEquals(List.of(6,2,4),c.get("topics"));assertFalse(c.containsKey("select"));
        assertTrue(PyCisTopicCli.products(c).containsAll(List.of("region-lineage.tsv","models/4/topic-region.tsv","models/2/cell-topic.tsv")));
        assertEquals(555,c.get("seed"));assertEquals(150,c.get("iterations"));
        assertEquals(Boolean.TRUE,c.get("alpha-by-topic"));assertEquals(Boolean.FALSE,c.get("eta-by-topic"));
        o.put("select","4");o.put("backend","mallet");o.put("workers","20");
        c=PyCisTopicCli.configuration("fit",o);
        assertEquals(4,c.get("select"));assertEquals(20,c.get("workers"));assertEquals("mallet",c.get("backend"));
    }
    @Test void rejectsInvalidCountsPriorsAndMismatchedSelections() {
        for (var pair:List.of(Map.entry("topics","2,2"),Map.entry("topics","0,2"),Map.entry("topics","2,"),
                Map.entry("select","7"),Map.entry("eta","0"),Map.entry("alpha","NaN"),Map.entry("workers","0"),
                Map.entry("mallet","/some/executable"))) {
            var o=fit();o.put(pair.getKey(),pair.getValue());
            assertThrows(RuntimeException.class,()->PyCisTopicCli.configuration("fit",o));
        }
    }
    @Test void originalBinarizationSupportsLiAucellAndOverrideParameters() {
        for (String method:List.of("li","aucell","ntop","yen","otsu")) {
            var c=PyCisTopicCli.configuration("binarize-upstream",Map.of("matrix","m","method",method,"target","cell","smooth","false"));
            assertEquals(method,c.get("method"));assertEquals("cell",c.get("target"));assertEquals(Boolean.FALSE,c.get("smooth"));
            assertEquals(100,c.get("nbins"));
        }
    }
    @Test void missingInputWritesProminentSkipAndRetryPreservesAttempt() throws Exception {
        var dest=base.resolve("out");
        String[] cmd={"fit","--matrix",base.resolve("absent").toString(),"--regions","r","--cells","c","--topics","2,4","--out",dest.toString()};
        var first=run(cmd);assertEquals(3,first.code(),first.text());assertTrue(first.text().contains("SKIP3"));
        String notice=Files.readString(dest.resolve("WARNINGS.md"));
        assertEquals(2,run(cmd).code());assertEquals(notice,Files.readString(dest.resolve("WARNINGS.md")));
        assertFalse(Files.exists(dest.resolve("results")));
    }
    @Test void unavailableMalletNeverFallsBackToADifferentAlgorithm() throws Exception {
        Path input=Files.writeString(base.resolve("fixture"),"input");
        Path dest=base.resolve("attempt");
        var r=run("fit","--matrix",input.toString(),"--regions",input.toString(),"--cells",input.toString(),
                "--topics","2,4","--backend","mallet","--mallet",base.resolve("missing-mallet").toString(),
                "--python",ProcessHandle.current().info().command().orElseThrow(),"--out",dest.toString());
        assertEquals(3,r.code(),r.text());assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("missing-mallet"));
        assertFalse(Files.exists(dest.resolve("results")));
    }
}
