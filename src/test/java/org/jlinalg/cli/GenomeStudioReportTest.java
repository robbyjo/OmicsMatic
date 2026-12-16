/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GenomeStudioReportTest {
    @TempDir Path dir;
    private static final String HEADER = "Sample ID\tSNP Name\tChr\tPosition\tAllele1 - Top\tAllele2 - Top\tAllele1 - Forward\tAllele2 - Forward\n";
    private static final String ROWS = "A\trs2\t2\t109\tA\tG\tT\tC\n"
            + "B\trs1\t1\t99\tC\tC\tG\tG\nA\trs1\t1\t99\t-\t-\t-\t-\nB\trs2\t2\t109\tI\tD\tD\tI\n";

    private int run(String... options) {
        var args = new java.util.ArrayList<>(List.of("plink-report"));
        args.addAll(Arrays.asList(options));
        var sink = new PrintStream(new ByteArrayOutputStream());
        return GenomeStudioCli.run(args.toArray(String[]::new), sink, sink);
    }

    @Test void unorderedGzippedRowsBecomeOrderedTopGenotypes() throws Exception {
        Path report = dir.resolve("final.txt.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(report))) {
            out.write(("\uFEFF[Header]\nContent\tassay\n[Data]\n" + HEADER + ROWS).getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0, run("--report", report.toString(), "--out", dir.resolve("top").toString()));
        assertEquals(List.of("2\trs2\t0\t109", "1\trs1\t0\t99"), Files.readAllLines(dir.resolve("top/genotypes.map")));
        assertEquals(List.of("A\tA\t0\t0\t0\t-9\tA G\t0 0", "B\tB\t0\t0\t0\t-9\tI D\tC C"),
                Files.readAllLines(dir.resolve("top/genotypes.ped")));
        assertFalse(Files.exists(dir.resolve("top/genotypes.sqlite")));
    }

    @Test void forwardStrandUsesExplicitPedigreeAndMarkerSelection() throws Exception {
        Path report = Files.writeString(dir.resolve("final"), HEADER + ROWS);
        Path map = Files.writeString(dir.resolve("reference.map"), "1 rs1 0.2 99\n2 rs2 1.5 109\n");
        Path fam = Files.writeString(dir.resolve("family.fam"), "F A dad mom 2 1\n");
        Path omit = Files.writeString(dir.resolve("omit"), "rs1\n");
        assertEquals(0, run("--report", report.toString(), "--out", dir.resolve("forward").toString(),
                "--strand", "forward", "--map", map.toString(), "--fam", fam.toString(), "--exclude-markers", omit.toString()));
        assertEquals("F\tA\tdad\tmom\t2\t1\tT C", Files.readString(dir.resolve("forward/genotypes.ped")).strip());
        assertEquals("2\trs2\t1.5\t109", Files.readString(dir.resolve("forward/genotypes.map")).strip());
    }
    @Test void legacyCsvListUsesMapAndPreservesQuotedAndRepeatedMetadata() throws Exception {
        String header = "[Header]\nNum SNPs,1000000\n[Data]\nSample.ID,SNP.Name,Allele1...Top,Allele2...Top,Comment\n";
        Files.writeString(dir.resolve("A.csv"), header + "A,m,A,G,\"note, with comma\"\n");
        Files.writeString(dir.resolve("B.csv"), header + "B,m,G,G,\"two\nlines\"\n");
        Path list = Files.writeString(dir.resolve("matrix.list"), "A.csv\nB.csv\n");
        Path map = Files.writeString(dir.resolve("markers.map"), "X m 0 16\n");
        assertEquals(0, run("--report-list", list.toString(), "--map", map.toString(), "--out", dir.resolve("joint").toString()));
        assertEquals(List.of("A\tA\t0\t0\t0\t-9\tA G", "B\tB\t0\t0\t0\t-9\tG G"),
                Files.readAllLines(dir.resolve("joint/genotypes.ped")));
    }

    @Test void namesTriallelicMarkerAndKeepsAllSourceAllelesInPed() throws Exception {
        String records = "S1\tm\t1\t10\tA\tA\tT\tT\nS2\tm\t1\t10\tA\tC\tT\tG\nS3\tm\t1\t10\tA\tG\tT\tC\n";
        Path report = Files.writeString(dir.resolve("three.tsv"), HEADER + records);
        Path out = dir.resolve("three");
        assertEquals(0, run("--report", report.toString(), "--out", out.toString()));
        assertEquals(List.of("marker\tobserved_alleles", "m\tACG"), Files.readAllLines(out.resolve("multiallelic-markers.tsv")));
        var ped = Files.readAllLines(out.resolve("genotypes.ped"));
        assertTrue(ped.get(0).endsWith("\tA A") && ped.get(1).endsWith("\tA C") && ped.get(2).endsWith("\tA G"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("including m"));
    }

    @Test void missingInputSkipsAndMalformedDataLeavesNoPartialReport() throws Exception {
        assertEquals(3, run("--report", dir.resolve("absent").toString(), "--out", dir.resolve("skip").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        var invalid = List.of(ROWS + ROWS.split("\n")[0] + "\n", ROWS.substring(0, ROWS.lastIndexOf("B\trs2")),
                ROWS.replace("I\tD", "-\tD"), ROWS.replace("B\trs2\t2\t109", "B\trs2\t2\t110"));
        for (int i = 0; i < invalid.size(); i++) {
            Path report = Files.writeString(dir.resolve("input" + i), HEADER + invalid.get(i));
            Path output = dir.resolve("bad" + i);
            assertEquals(2, run("--report", report.toString(), "--out", output.toString()));
            assertFalse(Files.exists(output.resolve("genotypes.ped")));
            assertFalse(Files.exists(output.resolve("genotypes.map")));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
        }
    }
}
