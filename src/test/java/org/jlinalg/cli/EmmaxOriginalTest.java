/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EmmaxOriginalTest {
    @TempDir Path temp;

    private int run(String operation,String... options) throws Exception {
        var args=new java.util.ArrayList<String>();
        args.add(operation);
        args.addAll(java.util.List.of(options));
        args.addAll(java.util.List.of("--out",temp.resolve("result").toString()));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return EmmaxOriginal.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void missingExecutableSkipsWithoutPublishingPartialResults() throws Exception {
        assertEquals(3,run("assoc-original","--runtime-version","beta-07Mar2010","--executable",temp.resolve("absent").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("executable"));
        assertFalse(Files.exists(temp.resolve("result/result.ps")));
    }

    @Test void invalidMethodFailsBeforeExecutingAnything() throws Exception {
        assertEquals(2,run("kin-original","--runtime-version","2012-02-10","--method","unknown"));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--method"));
    }

    @Test void acceptsRecode12DiploidCallsAndWholeMissingCalls() throws Exception {
        Path file=temp.resolve("test.tped");
        Files.writeString(file,"1 r1 0 1  1 2 0 0\n1\tr2\t0\t2\t2\t2\t1\t1\n");
        assertEquals(2,EmmaxOriginal.checkPredictors(file,2,false));
    }

    @Test void rejectsBaseLettersHalfMissingAndWrongSampleCount() throws Exception {
        Path file=temp.resolve("test.tped");
        for (String call : java.util.List.of("A C 2 1","1 0 1 2","1 2","1 2 2 2 0 0")) {
            Files.writeString(file,"1 r1 0 1 "+call+"\n");
            assertThrows(IOException.class,()->EmmaxOriginal.checkPredictors(file,2,false));
        }
    }
    @Test void quantitativePredictorsAcceptRealZeroNegativesAndAllThreeMissingTokens() throws Exception {
        Path data=temp.resolve("expression.tped");
        Files.writeString(data,"1 gene1 0 1 -3.43 0 19.5 1e-8 NA N ?\n");
        assertEquals(1,EmmaxOriginal.checkPredictors(data,7,true));
        for (String token : java.util.List.of(".","NaN","1.0f","1e999")) {
            Files.writeString(data,"1 gene1 0 1 "+token+"\n");
            assertThrows(IOException.class,()->EmmaxOriginal.checkPredictors(data,1,true));
        }
    }
}
