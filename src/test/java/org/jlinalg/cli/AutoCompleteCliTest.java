/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AutoCompleteCliTest {
    @TempDir Path temp;

    private int run(String... args) {
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return AutoCompleteCli.run(args, log, log);
        }
    }

    @Test void missingDependencyHasActionAndNoResults() throws Exception {
        Path csv = temp.resolve("fit.csv");
        Files.writeString(csv, "ID,a,b\nx,1,0\ny,2,1\n");
        Path out = temp.resolve("skipped");
        assertEquals(3, run("--input",csv.toString(),"--id-column","ID","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--allow-install"));
        assertFalse(Files.exists(out.resolve("results")));
    }

    @Test void applyUsesTrainingScaleAndKeepsStringIdentities() throws Exception {
        Path numeric = temp.resolve("model.omac");
        try (var model = new DataOutputStream(Files.newOutputStream(numeric))) {
            model.writeBytes("OMAC0001");
            model.writeInt(2); model.writeInt(1); model.writeInt(2);
            for (String name : new String[]{"a","b"}) {
                model.writeInt(1); model.writeBytes(name);
                model.writeDouble(name.equals("a") ? 2 : .9);
                model.writeDouble(name.equals("a") ? 1 : .3);
            }
            for (int layer = 0; layer < 2; layer++) {
                model.writeInt(2); model.writeInt(2);
                for (float weight : new float[]{0,1,1,0,0,0}) model.writeFloat(weight);
            }
        }
        Path input = temp.resolve("input.csv");
        Files.writeString(input, "b,ID,a\n,\"00,01\",1.0\n1,NA,\n");
        Path out = temp.resolve("predictions");
        assertEquals(0,run("--input",input.toString(),"--id-column","ID","--model",numeric.toString(),"--out",out.toString()));
        var lines = Files.readAllLines(out.resolve("imputed.csv"));
        assertEquals("b,ID,a",lines.get(0));
        assertTrue(lines.get(1).endsWith(",\"00,01\",1.0"));
        assertEquals(1.05, Double.parseDouble(lines.get(1).split(",")[0]), 1e-6);
        assertEquals("1,NA,2.0",lines.get(2));
        Path fail = temp.resolve("invalid");
        Files.writeString(input, "b,ID,a\n,001,1\n,001,2\n");
        assertEquals(2,run("--input",input.toString(),"--id-column","ID","--model",numeric.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("imputed.csv")));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("duplicate ID"));
    }
}
