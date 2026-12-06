/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class GisticRuntimeTest {
    @TempDir Path tmp;

    private Map<String,String> options() throws IOException {
        Map<String,String> o = new HashMap<>();
        o.put("segments",Files.writeString(tmp.resolve("two samples.seg"), "example").toString());
        o.put("refgene",Files.writeString(tmp.resolve("reference.mat"), "test").toString());
        return o;
    }

    @Test void constructsTheOriginalCliWithoutAddingScientificDefaultsOrSplittingPaths() throws Exception {
        Map<String,String> o = options();
        Path exe = tmp.resolve("original gistic2");
        List<String> plain = GisticRuntime.arguments(o,exe,tmp);
        assertEquals(List.of(exe.toString(),"-b",tmp + java.io.File.separator,"-seg",o.get("segments"),"-refgene",o.get("refgene")), plain);
        o.putAll(Map.of("broad-analysis","true","arm-peel","false","gene-gistic","1","confidence",".99","q-cutoff","1e-3",
                "sample-center","none","max-segments","4000"));
        var full = GisticRuntime.arguments(o,exe,tmp);
        for (var e : Map.of("-broad","1","-armpeel","0","-genegistic","1","-conf",".99","-qvt","1e-3",
                            "-scent","none","-maxseg","4000").entrySet())
            assertEquals(e.getValue(),full.get(full.indexOf(e.getKey())+1));
        o.putAll(Map.of("remove-x","true","save-gene","true","save-data","false","save-seg","false"));
        var lymphoma = GisticRuntime.arguments(o,exe,tmp);
        for (var e : Map.of("-rx","1","-savegene","1","-savedata","0","-saveseg","0").entrySet())
            assertEquals(e.getValue(),lymphoma.get(lymphoma.indexOf(e.getKey())+1));
        o.put("confidence","2.0");
        assertThrows(IOException.class, () -> GisticRuntime.arguments(o,exe,tmp));
    }

    @Test void distinguishesMissingRegisteredExecutableFromAFailedProgram() throws Exception {
        var o = options();
        Path work = Files.createDirectory(tmp.resolve("work")), stage = Files.createDirectory(tmp.resolve("diagnostics"));
        o.put("executable", tmp.resolve("missing").toString());
        assertThrows(NoSuchFileException.class, () -> GisticRuntime.run(o,work,stage,new HashMap<>()));
        // The JVM deliberately rejects the GISTIC arguments. This exercises external failure and log capture only.
        String java = System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java";
        o.put("executable",Path.of(System.getProperty("java.home"), "bin",java).toString());
        Map<String,Object> manifest = new HashMap<>();
        IOException failed = assertThrows(IOException.class, () -> GisticRuntime.run(o,work,stage,manifest));
        assertTrue(failed.getMessage().contains("GISTIC exited"));
        assertNotEquals(0,manifest.get("runtime_exit"));
        assertEquals(64,manifest.get("runtime_executable_sha256").toString().length());
        assertTrue(Files.size(stage.resolve("gistic.stderr.log"))>0);
        assertFalse(Files.exists(work.resolve("lesions.tsv")));
    }

    @Test void validatesCompleteZeroPeakOriginalResultAndRejectsMissingScores() throws Exception {
        Path raw = Files.createDirectory(tmp.resolve("raw")), normalized = Files.createDirectory(tmp.resolve("out"));
        Files.writeString(raw.resolve("all_lesions.conf_99.txt"), "Unique Name\tDescriptor\tWide Peak Limits\tPeak Limits\tRegion Limits"
                + "\tq values\tResidual q values after removing segments shared with higher peaks\tBroad or Focal\tAmplitude Threshold\tS1\n");
        assertThrows(IOException.class, () -> GisticRuntime.validate(raw,normalized));
        Files.writeString(raw.resolve("scores.gistic"), "Type\tChromosome\tStart\tEnd\t-log10(q-value)\tG-score\taverage amplitude\tfrequency\n"
                + "Amp\t1\t1\t100\t0.0\t0.00\t0\t0\n");
        var counts = GisticRuntime.validate(raw, normalized);
        assertEquals(0L,counts.get("lesions.tsv").longValue());
        assertEquals(1L,counts.get("scores.tsv").longValue());
    }
}
