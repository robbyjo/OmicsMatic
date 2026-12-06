/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class GisticCompareTest {
    @TempDir Path tmp;
    private static final String HEAD = "peak_id\tdirection\tchromosome\twide_start\twide_end\tq_value\tresidual_q_value\n";
    private Path report(String name, String data, String build) throws IOException {
        Path dir = Files.createDirectory(tmp.resolve(name));
        Files.writeString(dir.resolve("lesions.tsv"), HEAD + data);
        if (build != null) Files.writeString(dir.resolve("genome-build.txt"), build + "\n");
        return dir;
    }

    @Test void keepsOneToManyInclusiveIntersectionsAndExactDecimalDifferences() throws Exception {
        Path a = report("a", "A\tAMP\tchr1\t20\t30\t1e-390\t0.001\nB\tDEL\tchr2\t10\t10\t.2\t.4\n", "hg19");
        Path b = report("b", "X\tAMP\t1\t1\t20\t2e-390\t.004\nY\tAMP\t1\t20\t50\t3e-390\t.5\n"
                + "Z\tAMP\t2\t10\t10\t.2\t.4\n", "hg19");
        Path out = Files.createDirectory(tmp.resolve("result"));
        GisticCompare.write(a, b, "wide", out);
        List<String> pairs = Files.readAllLines(out.resolve("overlaps.tsv"));
        assertEquals(3, pairs.size());
        String[] first = pairs.get(1).split("\t", -1);
        assertEquals("X", first[1]);
        assertEquals("1", first[8]);
        assertEquals("30", first[9]);
        assertEquals(1.0/30, Double.parseDouble(first[12]));
        assertEquals("1E-390", first[15]);
        assertEquals("", first[21]);
        assertEquals("11", pairs.get(2).split("\t")[8]);
        List<String> unmatched = Files.readAllLines(out.resolve("unmatched.tsv"));
        assertEquals(3, unmatched.size());
        assertTrue(unmatched.get(1).endsWith("\topposite_direction_overlap_only"));
        assertTrue(unmatched.get(2).endsWith("\topposite_direction_overlap_only"));
        assertFalse(Files.exists(out.resolve("comparison-warning.txt")));
    }

    @Test void geneOnlyReportsDistinguishUnlistedAndNearestGenesAndWarnAboutBuild() throws Exception {
        Path a = Files.createDirectory(tmp.resolve("a")), b = Files.createDirectory(tmp.resolve("b"));
        for (Path dir : List.of(a,b)) {
            Files.writeString(dir.resolve("gene-peaks.tsv"), HEAD + "G1\tAMP\t1\t2\t6\t.1\t.2\n");
            Files.writeString(dir.resolve("peak-genes.tsv"), "peak_id\tgene_token\trelation\nG1\tA|B\tin_peak\n"
                    + "G1\tA|B\tin_peak\nG1\t[OTHER]\tnearest\n");
        }
        Path out = Files.createDirectory(tmp.resolve("wide"));
        GisticCompare.write(a, b, "wide", out);
        String pair = Files.readAllLines(out.resolve("overlaps.tsv")).get(1);
        assertTrue(pair.endsWith("\t1\t1\t1"));
        assertEquals(List.of("reference_peak\tobserved_peak\tgene_token","G1\tG1\tA|B"),
                Files.readAllLines(out.resolve("shared-genes.tsv")));
        assertTrue(Files.readString(out.resolve("comparison-warning.txt")).contains("both reports"));
        assertThrows(IOException.class, () -> GisticCompare.write(a,b,"peak",Files.createDirectory(tmp.resolve("narrow"))));
    }

    @Test void rejectsContradictoryAssemblyLabelsBeforePublishingOverlapRows() throws Exception {
        Path a = report("a", "", "GRCh37"), b = report("b", "", "GRCh38");
        Path out = Files.createDirectory(tmp.resolve("out"));
        assertTrue(assertThrows(IOException.class, () -> GisticCompare.write(a,b,"region",out)).getMessage().contains("differ"));
        assertFalse(Files.exists(out.resolve("overlaps.tsv")));
    }
}
