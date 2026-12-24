/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.JsonParser;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IdepCliTest {
    @TempDir Path dir;
    @Test void countProfileRetainsPinnedDefaultsAndUserOptions() throws Exception {
        var file=Files.writeString(dir.resolve("counts.tsv"),"gene\tcontrol\nA\t3\n");
        var result=IdepCli.request(Map.of("counts",file.toString(),"min-samples","3","seed","8"),dir);
        var j=JsonParser.parseString(Files.readString(result)).getAsJsonObject();
        assertEquals(2,j.get("schema").getAsInt());assertEquals(file.toString(),j.get("expression").getAsString());
        assertEquals(0.1,j.getAsJsonObject("analysis").get("fdr").getAsDouble());
        assertEquals(3,j.getAsJsonObject("preprocess").get("n_min_samples_count").getAsInt());
        assertEquals(8,j.getAsJsonObject("rng").get("seed").getAsInt());
        assertEquals("disabled",j.getAsJsonObject("mapping").get("mode").getAsString());
    }
    @Test void suppliedRequestIsPreservedAndRequiresExplicitMode() throws Exception {
        var file=Files.writeString(dir.resolve("req.json"),"{\"schema\":2}");
        assertEquals(file,IdepCli.request(Map.of("request",file.toString()),dir));
        assertThrows(IOException.class,()->IdepCli.request(Map.of("request",file.toString(),"seed","2"),dir));
        assertThrows(IOException.class,()->IdepCli.request(Map.of("request",file.toString(),"counts","x"),dir));
        Files.writeString(file,"{\"schema\":1}");assertThrows(IOException.class,()->IdepCli.request(Map.of("request",file.toString()),dir));
    }
    @Test void genuineSessionSkipsUnavailableInputs() {
        var text=new ByteArrayOutputStream();var stream=new PrintStream(text);
        var args=new String[]{"counts-original","--counts",dir.resolve("missing.tsv").toString(),"--out",dir.resolve("missing").toString()};
        assertEquals(3,IdepCli.run(args,stream,stream));assertTrue(text.toString().contains("Restore"));
    }
    @Test void helpAndUnknownOperationHaveDistinctStatus() {
        var text=new ByteArrayOutputStream();var stream=new PrintStream(text);
        assertEquals(0,IdepCli.run(new String[]{"--help"},stream,stream));assertTrue(text.toString().contains("preprocess"));
        assertTrue(text.toString().contains("counts-original"));assertEquals(2,IdepCli.run(new String[]{"other"},stream,stream));
    }
}
