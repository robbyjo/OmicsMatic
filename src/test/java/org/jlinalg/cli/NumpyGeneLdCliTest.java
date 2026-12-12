/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NumpyGeneLdCliTest {
    @TempDir Path tmp;
    private int run(String... options) {
        var argv = new ArrayList<>(List.of("numpy","gene-ld"));
        argv.addAll(List.of(options));
        argv.addAll(List.of("--no-config","--no-log"));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(argv.toArray(String[]::new),sink,sink);
        }
    }

    @Test void compressedPanelSupportsSignedLdFrequenciesAndSubsetCompletion() throws Exception {
        Path input=tmp.resolve("gene.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
            stream.write(("id\ta\tb\tc\none\t0\t2\t0\ntwo\t1\t1\t0\nthree\t2\t0\t1\nfour\t2\t0\t1\n")
                    .getBytes(StandardCharsets.UTF_8));
        }
        Path chosen=tmp.resolve("selected.tsv");
        Files.writeString(chosen,"id\ntwo\none\n");
        Path out=tmp.resolve("results");
        assertEquals(0,run("--input",input.toString(),"--ld-samples",chosen.toString(),
                "--absent-identity","true","--out",out.toString()));
        List<String> f=Files.readAllLines(out.resolve("frequencies.tsv"));
        assertEquals("a\t4\t0.625\t0.375\t2\tfalse",f.get(1));
        assertEquals("c\t4\t0.25\t0.25\t2\ttrue",f.get(3));
        List<String> ld=Files.readAllLines(out.resolve("ld.tsv"));
        assertEquals("id\ta\tb\tc",ld.get(0));
        assertEquals(-1,Double.parseDouble(ld.get(1).split("\t")[2]),1e-14);
        assertEquals("c\t0.0\t0.0\t1.0",ld.get(3));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Identity completion"));
    }

    @Test void malformedInputFailsAtomicallyAndUnavailableInputSkips() throws Exception {
        Path input=tmp.resolve("gene.tsv");
        Files.writeString(input,"id\tsnp\na\t0\na\t1\n");
        Path out=tmp.resolve("duplicate");
        assertEquals(2,run("--input",input.toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("frequencies.tsv")));
        Files.writeString(input,"id\tsnp\na\t2\nb\t.\n");
        Path subset=tmp.resolve("members.tsv");
        Files.writeString(subset,"id\nother\n");
        assertEquals(2,run("--input",input.toString(),"--ld-samples",subset.toString(),"--out",tmp.resolve("absent").toString()));
        assertEquals(2,run("--input",input.toString(),"--missing","error","--out",tmp.resolve("missing").toString()));
        assertEquals(3,run("--input",tmp.resolve("unknown.tsv").toString(),"--out",tmp.resolve("skip").toString()));
        assertEquals(2,run("--input",input.toString(),"--reference-version","1.24.4","--out",tmp.resolve("version").toString()));
    }
}
