/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class FlexiDotCliTest {
    @TempDir Path tmp;
    private Path fa(String name,String body) throws IOException { return Files.writeString(tmp.resolve(name),body); }
    private String read(String file) throws IOException { return Files.readString(tmp.resolve("out").resolve(file)); }
    private int run(String... args) {
        var v = new ArrayList<String>();
        v.add("pair");
        v.addAll(Arrays.asList(args));
        v.add("--out");
        v.add(tmp.resolve("out").toString());
        var log = new PrintStream(OutputStream.nullOutputStream());
        return FlexiDotCli.run(v.toArray(String[]::new),log,log);
    }
    @Test void studyInputsAndWarnings() throws IOException {
        Path x = fa("x.fa",">chrX:100-149 locus\n"+"A".repeat(50));
        Path y = tmp.resolve("y.fa.gz");
        try (var z = new GZIPOutputStream(Files.newOutputStream(y))) {
            z.write((">one long name\ntt--"+"t".repeat(48)+"\n>two\nC\n").getBytes());
        }
        assertEquals(0,run("--reads",y.toString(),"--reference",x.toString()));
        assertTrue(read("pairs.tsv").contains("chrX:100-149\tone\t50\t50\t0\t0.000\t50\t100.000\t1\tcompleted"));
        assertTrue(read("pairs.tsv").contains("two\t50\t1\t0\t0.000\t0\t0.000\t0\tNO_RESULT"));
        assertEquals(3,read("pairs.tsv").lines().count());
        assertTrue(read("segments.tsv").contains("pair-000001\t-\t1\t50\t50\t1\t50"));
        assertTrue(read("WARNINGS.md").contains("Removed 2 gap"));
        assertTrue(read("WARNINGS.md").contains("shorter"));
        assertTrue(read("plots/pair-000001.svg").contains("data-strand=\"-\""));
        assertTrue(read("manifest.yaml").contains(FollowupSupport.hash(y)));
        assertTrue(read("manifest.yaml").contains(FollowupSupport.hash(x)));
        assertTrue(read("analysis-status.json").contains("completed"));
    }
    @Test void orderAndFirstOnly() throws IOException {
        String file = fa("in.fa",">C\nAA\n>A\nAA\n>B\nAA").toString();
        assertEquals(0,run("--fasta",file,"--word-size","2","--first-only","true"));
        var r = read("pairs.tsv").lines().toList();
        assertEquals(3,r.size());
        assertTrue(r.get(1).startsWith("pair-000001\tA\tC"));
        assertTrue(r.get(2).startsWith("pair-000002\tB\tC"));
        assertTrue(read("WARNINGS.md").contains("differs"));
    }
    @Test void noResultAndCollision() throws IOException {
        String input = fa("test.fa",">z\nA\n>c\nT\n>b\nC\n").toString();
        assertEquals(0,run("--fasta",input));
        assertEquals(4,read("pairs.tsv").lines().count());
        assertTrue(read("pairs.tsv").contains("\tb\tc\t"));
        assertEquals(1,read("segments.tsv").lines().count());
        assertTrue(read("analysis-status.json").contains("NO_RESULT"));
        String before = read("manifest.yaml");
        assertEquals(2,run("--fasta",input,"--word-size","1"));
        assertEquals(before,read("manifest.yaml"));
    }
    @Test void missingFile() throws IOException {
        assertEquals(3,run("--fasta",tmp.resolve("absent").toString()));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
        assertFalse(Files.exists(tmp.resolve("out/plots")));
    }
    @ParameterizedTest @ValueSource(strings={">a\nN",">a\nA\n>a duplicate\nC",">a\n---\n>b\nA",">a\n>b\nT",
            "> \nAC\n>b\nT",">a\nAX\n>b\nC","T\n>b\nG",">a\nA\n>b\nU"," \n"})
    void invalidFasta(String content) throws IOException {
        assertEquals(2,run("--fasta",fa("in.fa",content).toString()));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
        for (String f : List.of("plots","segments.tsv","pairs.tsv","run"))
            assertFalse(Files.exists(tmp.resolve("out").resolve(f)));
    }
    @Test void singleReferenceRequired() throws IOException {
        var p = fa("two.fa",">a\nA\n>b\nT");
        assertEquals(2,run("--reference",p.toString(),"--reads",p.toString()));
        assertTrue(read("WARNINGS.md").contains("one extracted"));
    }
    @ParameterizedTest @ValueSource(strings={"--style","--word-size","--first-only","--reference","--reads"})
    void badSettings(String option) throws IOException {
        assertEquals(2,run("--fasta",fa("x",">a\nA\n>b\nT").toString(),option,"0"));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
    }
}
