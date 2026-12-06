/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class GisticResultsTest {
    @TempDir Path tmp;
    private static final String LESIONS = "Unique Name\tDescriptor\tWide Peak Limits\tPeak Limits\tRegion Limits\tq values"
            + "\tResidual q values after removing segments shared with higher peaks\tBroad or Focal\tAmplitude Threshold\tS1\tS2\t\n";
    private static final String SCORES = "Type\tChromosome\tStart\tEnd\t-log10(q-value)\tG-score\taverage amplitude\tfrequency\n";
    private static final String POINTS = "Type\tChromosome\tPosition\tPosition_offset\tqvalue(-log10)\tG-score\taverage_amplitude\tfrequency\n";

    private Path input(String name, String text) throws IOException {
        return Files.writeString(tmp.resolve(name), text);
    }

    private static String lesion(int id, boolean actual, String values) {
        String bounds = id == 1 ? "100-200" : "300-400";
        String limits = "chr1:" + bounds + "(probes " + id + ":" + (id + 1) + ")";
        return "Amplification Peak  " + id + (actual ? " - CN values" : "") + "\t1p12\t" + limits + "\t" + limits
                + "\tchr1:90-405(markers 1:5)\t1.0e-120\t0.052500\t\t"
                + (actual ? "Actual Copy Change Given" : "0: t<0.1; 1: t<0.9; 2: t>0.9") + "\t" + values + "\t\n";
    }

    private static String genes() {
        return "cytoband\t1p12\t1p12\t\nq value\t1e-120\t1e-120\t\nresidual q value\t0.0525\t0.0525\t\n"
                + "wide peak boundaries\tchr1:300-400\tchr1:100-200\t\ngenes in wide peak\t[NEAREST]\tA|B\t\n\t\tC\n";
    }

    @Test void unorderedGeneColumnsJoinToTheCorrectLesionAndPreserveAllSectionsAndGeneTokens() throws Exception {
        Path l = input("all_lesions.tsv", LESIONS + lesion(1, false, "1\t0") + lesion(2, false, "0\t2")
                + lesion(1, true, ".5000\t-1.0") + lesion(2, true, "0\t0.90"));
        Path g = input("amp_genes.tsv", genes());
        var counts = GisticResults.write(l, g, null, null, null, tmp);
        assertEquals(2L, counts.get("lesions.tsv").longValue());
        assertEquals(8L, counts.get("sample-values.tsv").longValue());
        assertEquals(3L, counts.get("peak-genes.tsv").longValue());
        assertEquals("AMP:1\tAMP\t1\t1p12\t1.0e-120\t0.052500\t\tchr1\t100\t200\t1\t2\t100\t200\t1\t2\t90\t405\t1\t5",
                Files.readAllLines(tmp.resolve("lesions.tsv")).get(1));
        assertEquals("AMP:2\tAMP\t1\t1p12\t1e-120\t0.0525\tchr1\t300\t400",
                Files.readAllLines(tmp.resolve("gene-peaks.tsv")).get(1));
        assertEquals(List.of("peak_id\tgene_index\tgene_token\trelation", "AMP:2\t1\t[NEAREST]\tnearest",
                "AMP:1\t1\tA|B\tin_peak", "AMP:1\t2\tC\tin_peak"), Files.readAllLines(tmp.resolve("peak-genes.tsv")));
        assertTrue(Files.readString(tmp.resolve("sample-values.tsv")).contains("AMP:1\tactual\tActual Copy Change Given\tS1\t.5000"));
    }

    @Test void acceptsRaggedCompressedGeneOnlyReportAndMissingDirection() throws Exception {
        Path file = tmp.resolve("del_genes.txt.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(file))) {
            gz.write(genes().replace("\t\tC\n", "\tB\n").getBytes(StandardCharsets.UTF_8));
        }
        var counts = GisticResults.write(null, null, file, null, null, tmp);
        assertEquals(2L, counts.get("gene-peaks.tsv").longValue());
        assertTrue(Files.readString(tmp.resolve("peak-genes.tsv")).contains("DEL:G1\t2\tB\tin_peak"));
        assertFalse(Files.exists(tmp.resolve("lesions.tsv")));
    }

    @Test void refusesCrossRunGenesIncompleteSectionsAndReversedCoordinates() throws Exception {
        Path full = input("lesions.txt", LESIONS + lesion(1, false, "1\t0") + lesion(2, false, "0\t2"));
        Path mismatch = input("genes.txt", genes().replace("chr1:300-400", "chr1:301-400"));
        IOException mismatchError = assertThrows(IOException.class, () -> GisticResults.write(full, mismatch, null, null, null,
                Files.createDirectory(tmp.resolve("crossrun"))));
        assertTrue(mismatchError.getMessage().contains("same run"));
        Path incomplete = input("partial.txt", Files.readString(full) + lesion(2, true, "0\t0.90"));
        assertThrows(IOException.class, () -> GisticResults.write(incomplete, null, null, null, null,
                Files.createDirectory(tmp.resolve("incomplete"))));
        Path bad = input("bad-coordinates", LESIONS + lesion(1, false, "1\t0").replace("100-200", "200-100"));
        assertThrows(IOException.class, () -> GisticResults.write(bad, null, null, null, null,
                Files.createDirectory(tmp.resolve("reversed"))));
    }

    @Test void retainsOriginalScoresUnderflowAndArmSignificance() throws Exception {
        Path s = input("scores.gistic", SCORES + "Amp\t 1\t1\t5\t-0.000000\t.20\t0.4\t0.5\nDel\t2\t3\t3\tInf\t1.00\tNaN\t0\n");
        Path a = input("arms.txt", "Arm\t# Genes\tAmp frequency\tAmp z-score\tAmp q-value\tDel Frequency\tDel z-score\tDel q-value\n"
                + "1p\t1300\t0.22\t1.43\t1e-400\t0.31\t7.71\t2.88e-14\n");
        var counts = GisticResults.write(null, null, null, s, a, tmp);
        assertEquals(2L, counts.get("scores.tsv").longValue());
        assertEquals("AMP\t1\t1\t5\t-0.000000\t.20\t0.4\t0.5\t", Files.readAllLines(tmp.resolve("scores.tsv")).get(1));
        assertTrue(Files.readString(tmp.resolve("arms.tsv")).contains("\t1e-400\t"));
        assertFalse(Files.exists(tmp.resolve("score-annotations.tsv")));
    }

    @Test void acceptsTheAuthorsOriginalPerlPointSeriesHeader() throws Exception {
        String header = POINTS.replace("qvalue(-log10)", "-log10(q-value)");
        Path s = input("author.tsv", header + "Amp\t1\t1\t1\t0\t0\t0\t0\nAmp\t1\t10750\t10750\t0\t0\t0\t0\n");
        var counts = GisticResults.write(null, null, null, s, null, tmp);
        assertEquals(2L, counts.get("scores.tsv").longValue());
        assertEquals("AMP\t1\t10750\t10750\t0\t0\t0\t0\t10750", Files.readAllLines(tmp.resolve("scores.tsv")).get(2));
    }

    @Test void preservesSamePositionScoreTransitionsAndInterleavedFigureLabels() throws Exception {
        Path s = input("figure.tsv", POINTS + "Del\t2\t100\t1100\t0.800\t0.4\t0.1\t0.2\n"
                + "Gene_del\t2\t100\t1100\tNA\tNA\tGENE1, GENE2\tNA\nDel\t2\t100\t1100\t1.25\t.5\t.2\t.3\n"
                + "Chr\t2\tNA\tNA\tNA\tNA\tNA\tNA\n");
        var counts = GisticResults.write(null, null, null, s, null, tmp);
        assertEquals(2L, counts.get("score-annotations.tsv").longValue());
        assertEquals(List.of("DEL\t2\t100\t100\t0.800\t0.4\t0.1\t0.2\t1100", "DEL\t2\t100\t100\t1.25\t.5\t.2\t.3\t1100"),
                Files.readAllLines(tmp.resolve("scores.tsv")).subList(1, 3));
        assertEquals(List.of("source_row\t" + POINTS.stripTrailing(), "2\tGene_del\t2\t100\t1100\tNA\tNA\tGENE1, GENE2\tNA",
                "4\tChr\t2\tNA\tNA\tNA\tNA\tNA\tNA"), Files.readAllLines(tmp.resolve("score-annotations.tsv")));
    }
}
