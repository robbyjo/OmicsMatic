/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BiocGenericsCliTest {
    @TempDir Path dir;

    private int run(String name,String op,String... flags) throws Exception {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(name).toString()));
        args.addAll(List.of(flags));
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            return BiocGenericsCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void rejectsAmbiguousInputOrType() throws Exception {
        var f=Files.writeString(dir.resolve("vector.tsv"),"value\n9\n11\n");
        assertEquals(2,run("both","sort-original","--values",f.toString(),"--rds",f.toString()));
        assertEquals(2,run("type","sort-original","--rds",f.toString(),"--type","integer"));
        assertEquals(2,run("invalid","sort-original","--values",f.toString(),"--na-placement","middle"));
        assertFalse(Files.exists(dir.resolve("both/sorted.tsv")));
    }

    @Test void missingRuntimeAndResourceProduceActionableSkips() throws Exception {
        var input=Files.writeString(dir.resolve("vector.tsv"),"value\n1\n");
        assertEquals(3,run("runtime","sort-original","--values",input.toString(),"--rscript",dir.resolve("no-Rscript").toString()));
        assertTrue(Files.readString(dir.resolve("runtime/WARNINGS.md")).contains("--rscript"));
        assertEquals(3,run("resource","organism-original","--ensdb",dir.resolve("unknown.sqlite").toString()));
        assertFalse(Files.exists(dir.resolve("resource/organism.tsv")));
    }
}
