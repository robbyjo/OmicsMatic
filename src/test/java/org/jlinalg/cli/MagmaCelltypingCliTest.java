/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MagmaCelltypingCliTest {
    @TempDir Path temp;
    static final String HEADER="Celltype\tTYPE\tOBS_GENES\tBETA\tBETA_STD\tSE\tP\tEnrichmentMode\tinput_level\n";
    static final String LINEAR="Astro\tCOVAR\t120\t.42\t.37\t.02\t.004\tLinear\t2\n";
    static final String TOP="Astro\tSET\t26\t-.2\t-.1\t.11\t.2\tTop 10%\t2\n";

    @Test void allRequestedModesHaveMeasuredRows() throws Exception {
        Path p=Files.writeString(temp.resolve("table"),HEADER+LINEAR+TOP);
        var warnings=new ArrayList<String>();
        assertEquals(Map.of("Linear",1,"Top 10%",1),MagmaCelltypingOriginal.inspect(p,MagmaCelltypingOriginal.modes("both"),2,warnings));
        assertTrue(warnings.isEmpty());
    }
    @Test void originalMissingProbabilityIsReportedBesideValidResult() throws Exception {
        String missing=LINEAR.replace("Astro","OPC").replace(".004","NA");
        Path p=Files.writeString(temp.resolve("table"),HEADER+LINEAR+missing);
        var warnings=new ArrayList<String>();
        assertEquals(2,MagmaCelltypingOriginal.inspect(p,List.of("Linear"),2,warnings).get("Linear"));
        assertTrue(warnings.get(0).contains("1 missing P"));
        Files.writeString(p,HEADER+missing);
        assertThrows(IOException.class,()->MagmaCelltypingOriginal.inspect(p,List.of("Linear"),2,warnings));
    }
    @Test void incompleteOrDuplicatedModeResultsFail() throws Exception {
        Path p=temp.resolve("table");
        for(String content:List.of(HEADER+LINEAR,HEADER+TOP+TOP,HEADER+LINEAR+TOP.replace("SET","COVAR"),
                HEADER+LINEAR+TOP.replace("Top 10%","Linear"),HEADER+LINEAR+TOP.replace(".2\tTop","1.1\tTop"),
                HEADER+LINEAR+TOP.replace("10%\t2","10%\t1"),"Celltype\tP\nAstro\t0.1\n")) {
            Files.writeString(p,content);
            assertThrows(IOException.class,()->MagmaCelltypingOriginal.inspect(p,MagmaCelltypingOriginal.modes("both"),2,new ArrayList<>()));
        }
    }
    @Test void missingInputsProduceDurableActionableSkip() throws Exception {
        Path dest=temp.resolve("output");
        var buffer=new ByteArrayOutputStream();var stream=new PrintStream(buffer);
        assertEquals(3,MagmaCelltypingCli.run(new String[]{"run","--genes-raw",temp.resolve("absent").toString(),
                "--genes-out","anything","--ctd","cells.rds","--out",dest.toString()},stream,stream));
        assertTrue(buffer.toString().contains("SKIP3"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dest.resolve("results.tsv")));
    }
    @Test void badModeOrOccupiedOutputFailsWithoutOverwriting() throws Exception {
        var buffer=new ByteArrayOutputStream();var stream=new PrintStream(buffer);
        Path dest=temp.resolve("result");
        assertEquals(2,MagmaCelltypingCli.run(new String[]{"run","--mode","conditional","--out",dest.toString()},stream,stream));
        String warnings=Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("linear, top-decile or both"));
        assertEquals(2,MagmaCelltypingCli.run(new String[]{"run","--out",dest.toString()},stream,stream));
        assertEquals(warnings,Files.readString(dest.resolve("WARNINGS.md")));
    }
    @Test void helpIncludesNativeAndOriginalOperations() {
        var buffer=new ByteArrayOutputStream();var stream=new PrintStream(buffer);
        assertEquals(0,MagmaCelltypingCli.run(new String[]{"--help"},stream,stream));
        for(String op:List.of("run","prepare-covariates","combine-results")) assertTrue(buffer.toString().contains("magma-celltyping "+op));
    }
}
