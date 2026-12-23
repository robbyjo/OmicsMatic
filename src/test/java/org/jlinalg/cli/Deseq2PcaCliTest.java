/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Deseq2PcaCliTest {
    @TempDir Path root;
    private static final String MATRIX = """
            gene\t001\tNA\tS & <3>\t四
            first\t-3\t-3\t3\t3
            two\t1\t-1\t1\t-1
            three\t2\t-2\t-2\t2
            last\t0\t0\t0\t0
            """;
    private static final String META = """
            sample\tcondition\tdonor
            001\tA\t1
            NA\tA\t2
            S & <3>\tB&<\t1
            四\tB&<\t2
            """;

    private Path check(int rc, String matrix, String meta, String... args) throws Exception {
        var opts = new ArrayList<>(List.of("pca","--out",root.resolve("dest").toString(),"--no-config","--no-log"));
        if (matrix != null) {
            Path file = root.resolve("expr.tsv.gz");
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
                gzip.write(matrix.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
            opts.addAll(List.of("--matrix",file.toString()));
        }
        if (meta != null) {
            opts.addAll(List.of("--metadata",Files.writeString(root.resolve("samples.tsv"),meta).toString()));
        }
        opts.addAll(Arrays.asList(args));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(rc,Deseq2NormalizationCli.run(opts.toArray(String[]::new),stream,stream),log::toString);
        }
        var dir = root.resolve("dest");
        String warn = Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+rc));
        if (rc != 0) {
            for (String file : List.of("scores.tsv","variance.tsv","loadings.tsv","pca.svg"))
                assertFalse(Files.exists(dir.resolve(file)));
            String code = rc==3 ? "SKIP3" : "FAIL2";
            assertTrue(warn.contains(code) && log.toString().contains(code));
        } else assertTrue(warn.contains("EXPLORATORY PCA"));
        return dir;
    }

    @Test void defaultColorFractionsAndEscaping() throws Exception {
        var dir = check(0,MATRIX,META);
        var scores = Files.readAllLines(dir.resolve("scores.tsv"));
        assertEquals("PC1\tPC2\tgroup\tname\tmeta.condition\tmeta.donor",scores.get(0));
        assertTrue(scores.get(2).endsWith("\tA\tNA\tA\t2"));
        assertTrue(scores.get(4).endsWith("\tB&<\t四\tB&<\t2"));
        var axes = Files.readAllLines(dir.resolve("variance.tsv"));
        assertEquals(9.0/14,Double.parseDouble(axes.get(1).split("\t")[2]),1e-12);
        assertEquals(4.0/14,Double.parseDouble(axes.get(2).split("\t")[2]),1e-12);
        var svg = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("pca.svg").toFile());
        var circles = svg.getElementsByTagName("circle");
        assertEquals(4,circles.getLength());
        assertEquals("S & <3> · B&<",circles.item(2).getTextContent());
        assertTrue(svg.getDocumentElement().getTextContent().contains("PC1 (64% variance)"));
    }

    @Test void reverseAxesAndChooseGroupOrder() throws Exception {
        var dir = check(0,MATRIX.replace("gene","feature_id"),META.replace("sample","sample_id"),
                "--ntop","3","--pcs","3,1","--intgroup","donor,condition");
        var scores = Files.readAllLines(dir.resolve("scores.tsv"));
        assertTrue(scores.get(0).startsWith("PC3\tPC1\t"));
        assertTrue(scores.get(1).endsWith("\t1:A\t001\tA\t1"));
        var loadings = Files.readAllLines(dir.resolve("loadings.tsv"));
        assertEquals(4,loadings.size());
        assertTrue(loadings.get(2).startsWith("three\t3\t"));
        assertTrue(loadings.get(3).startsWith("two\t2\t"));
    }

    @Test void flat() throws Exception {
        var dir = check(0,MATRIX.replace("gene","feature").replaceAll("(?m)(?<=\\t)-?[0-9](?=\\t|$)","0.1"),META);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("ZERO VARIANCE"));
        assertTrue(Files.readString(dir.resolve("variance.tsv")).contains("NaN"));
        assertTrue(Files.readString(dir.resolve("pca.svg")).contains("variance undefined"));
    }

    @Test void collidingGroupLabels() throws Exception {
        var dir = check(0,MATRIX,META.replace("A\t1","A:\t1").replace("A\t2","A\t:1"),"--intgroup","condition,donor");
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("GROUP COLLISION"));
    }

    @Test void missing() throws Exception { check(3,MATRIX,null); }
    @Test void nonexistent() throws Exception { check(3,null,META,"--matrix",root.resolve("absent").toString()); }
    @Test void duplicateSample() throws Exception { check(2,MATRIX.replace("001","NA"),META); }
    @Test void duplicateFeature() throws Exception { check(2,MATRIX.replace("last","two"),META); }
    @Test void invalidValueEvenIfUnselected() throws Exception {
        check(2,MATRIX.replace("last\t0","last\tNA"),META,"--ntop","2");
    }
    @Test void repeatedAxis() throws Exception { check(2,MATRIX,META,"--pcs","2,2"); }
    @Test void missingAxis() throws Exception { check(2,MATRIX,META,"--ntop","2","--pcs","1,3"); }
    @Test void repeatedColorColumn() throws Exception { check(2,MATRIX,META,"--intgroup","condition,condition"); }
    @Test void unknownColorColumn() throws Exception { check(2,MATRIX,META,"--intgroup","group"); }
    @Test void wrongOrder() throws Exception { check(2,MATRIX,META.replace("001","1")); }
    @Test void extra() throws Exception { check(2,MATRIX,META+"S\tA\t2\n"); }
    @Test void blankGroup() throws Exception { check(2,MATRIX,META.replace("001\tA","001\t")); }
}
