/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatplotlibDiscoveryTest {
    @TempDir Path temp;
    private int run(Path input,String out,String... options) {
        var args = new ArrayList<>(List.of("qtl-discovery","--input",input.toString(),"--out",temp.resolve(out).toString()));
        args.addAll(List.of(options));
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return MatplotlibCli.run(args.toArray(String[]::new),log,log);
        }
    }
    private Path input() throws Exception {
        Path file = temp.resolve("associations.tsv.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(file))) {
            gz.write("gene_id\tpval_nominal\nA\t0.4\nA\t0.1\nB\t0.01\nC\t0\n".getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }
    @Test void choosesMinimaAndExcludesTies() throws Exception {
        assertEquals(0,run(input(),"one","--title","Blood <QTL>","--max-logp","2","--steps-per-unit","1"));
        var rows = Files.readAllLines(temp.resolve("one/discovery.tsv"));
        assertEquals(4,rows.size());
        assertEquals("3",rows.get(1).split("\t")[3]); assertEquals("2",rows.get(2).split("\t")[3]); assertEquals("1",rows.get(3).split("\t")[3]);
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("one/discovery.svg").toFile());
        assertEquals("Blood <QTL>",doc.getElementsByTagName("title").item(0).getTextContent());
        assertTrue(Files.readString(temp.resolve("one/WARNINGS.md")).contains("zero"));
    }
    @Test void incompleteReleasesBoundTheCounts() throws Exception {
        assertEquals(0,run(input(),"bounds","--tested-count","5","--release-p-cutoff","0.05","--max-logp","2","--steps-per-unit","1"));
        var rows = Files.readAllLines(temp.resolve("bounds/discovery.tsv"));
        var a = rows.get(2).split("\t"); var b = rows.get(3).split("\t");
        assertEquals("NA",a[3]); assertEquals("2",a[6]); assertEquals("5",a[7]);
        assertEquals("1",b[3]); assertEquals("1",b[6]); assertEquals("1",b[7]);
        assertTrue(Files.readString(temp.resolve("bounds/discovery.svg")).contains("id=\"bounds\""));
    }
    @Test void includesAllMissingFeaturesInDenominator() throws Exception {
        Path x=Files.writeString(temp.resolve("x.tsv"),"gene_id\tpval_nominal\nA\tNA\nB\t0.005\nB\tNA\n");
        assertEquals(0,run(x,"missing","--max-logp","2","--steps-per-unit","1"));
        var r=Files.readAllLines(temp.resolve("missing/discovery.tsv")).get(3).split("\t");
        assertEquals("2",r[4]); assertEquals("1",r[6]); assertEquals("2",r[7]);
    }
    @Test void invalidInputsLeaveWarnings() throws Exception {
        assertEquals(2,run(input(),"bad-n","--tested-count","2"));
        assertFalse(Files.exists(temp.resolve("bad-n/discovery.svg")));
        assertTrue(Files.readString(temp.resolve("bad-n/WARNINGS.md")).contains("tested-count"));
        Path x=Files.writeString(temp.resolve("bad.tsv"),"gene_id\tpval_nominal\nA\t1.2\n");
        assertEquals(2,run(x,"bad-p")); assertTrue(Files.readString(temp.resolve("bad-p/WARNINGS.md")).contains("[0,1]"));
    }
}
