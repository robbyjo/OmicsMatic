/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenHotmapsResultsTest {
    @TempDir Path root;
    private static final String MTCO = "HUGO Symbol\tTumor Type\tSequence Ontology Transcript\tCRAVAT Res"
            + "\tRef AA\tchromosome\tgenomic position\tMin p-value\tq-value";
    private static final String GENES = "GENE\tCancer_Type\tTOTAL_HSP\tTOTAL_RES_HSP\tMEDIAN_RES_HSP"
            + "\tMin p-value\tq-value\n";
    private static final String FIRST = "ABC\tTEST\tT1\t11\tA\tchr1\t51,52,53\t0.01\t0.04";
    private static final String SECOND = "ABC\tTEST\tT1\t12\tK\tchr1\t54,55,56\t0.02\t0.04";
    private static final String THIRD = "XYZ\tTEST\tT2\t11\tC\tchr2\t51,50,49\t0.123456789012\t0.2";
    private static final String FOURTH = "XYZ\tTEST\tT3\t20\tQ\tchr2\t11,10,9\t0.3\t0.3";
    private static final String ROWS = String.join("\n", MTCO, FIRST, SECOND, THIRD, FOURTH) + "\n";
    private static final String SUMMARY = GENES + "ABC\tTEST\t1\t2\t2.0\t0.01\t0.04\n"
            + "XYZ\tTEST\t0\t0\t0\t0.3\t0.3\nXYZ\tTEST\t0\t0\t0\t0.123456789012\t0.2\n";
    private static final String CLUSTERS = "genomic position hg19\t" + MTCO + "\n"
            + "51,52,53\t" + FIRST.replace("51,52,53", "151,152,153") + "\n"
            + "51,50,49\t" + THIRD.replace("51,50,49", "21,20,19") + "\n";
    private final List<String> warnings = new ArrayList<>();

    private Path gzip(String name, String contents) throws IOException {
        Path path = root.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(contents.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private Map<String,Object> check(String genes, String clusters, String nativeTable) throws IOException {
        return IntogenHotmapsResults.check(gzip("TEST.out.gz", genes), gzip("TEST.clusters.gz", clusters),
                Files.writeString(root.resolve("mtco"), ROWS), Files.writeString(root.resolve("native"), nativeTable),
                "TEST", warnings);
    }

    @Test void comparesNativeAndTranscriptScoresAndCountsDroppedLifts() throws IOException {
        var stats = check(SUMMARY, CLUSTERS, ROWS.replace("0.123456789012", "0.1234567890123456"));
        assertEquals(4, stats.get("corrected_rows"));
        assertEquals(3, stats.get("gene_rows"));
        assertEquals(2, stats.get("genes"));
        assertEquals(1, stats.get("region_genes"));
        assertEquals(1, stats.get("repeated_gene_rows"));
        assertEquals(2, stats.get("cluster_rows"));
        assertEquals(2, stats.get("liftover_skipped"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("transcript")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("liftover")));
    }

    @Test void permitsBlankDataFrameOnlyWithWarningAndValidGzip() throws IOException {
        assertEquals(4, check(SUMMARY, "\n", ROWS).get("liftover_skipped"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("4 of 4")));
        assertThrows(IOException.class, () -> check(SUMMARY, "", ROWS));
        assertThrows(IOException.class, () -> check(SUMMARY, "\n" + CLUSTERS, ROWS));
        assertThrows(IOException.class, () -> IntogenHotmapsResults.check(gzip("genes", SUMMARY),
                Files.writeString(root.resolve("plain"), "\n"), root.resolve("mtco"), root.resolve("native"),
                "TEST", warnings));
    }

    @Test void rejectsMismatchInEitherCorrectedTableOrClusterRows() {
        for (String table : List.of(ROWS.replace("0.01\t", "0.011\t"), ROWS.replace("0.2\n", "NaN\n"),
                ROWS.replace("T1", "T9"), ROWS.replace("TEST", "BAD"), ROWS.replace(SECOND + "\n", ""),
                ROWS + FIRST + "\n", ROWS.replace("chr1", "chr3")))
            assertThrows(IOException.class, () -> check(SUMMARY, CLUSTERS, table));
        for (String clusters : List.of(CLUSTERS.replace("51,52,53", "11,12,13"), CLUSTERS.replace("151,", "0,"),
                CLUSTERS.replace("TEST", "OTHER"), CLUSTERS.replace("21,20,19", "21,20"),
                CLUSTERS.replace("0.04", "0.06"), CLUSTERS + "51,52,53\t" + FIRST + "\n"))
            assertThrows(IOException.class, () -> check(SUMMARY, clusters, ROWS));
    }

    @Test void rejectsMissingOrAlteredGeneMinimaAndImpossibleRegionCounts() {
        for (String genes : List.of(SUMMARY.replace("0.01\t", "0.02\t"), SUMMARY.replace("0.3\t0.3", "0.2\t0.3"),
                SUMMARY.replace("0.04", "Infinity"), SUMMARY.replace("0.04", "1.01"),
                SUMMARY.replace("2.0", "1.5"), SUMMARY.replace("TEST", "OTHER"),
                SUMMARY.replace("\t1\t2\t", "\t3\t2\t"), SUMMARY.replace("XYZ\tTEST\t0\t0\t0\t0.3\t0.3\n", ""),
                SUMMARY.replace("TOTAL_HSP", "hotspots"), SUMMARY + "ABC\tTEST\t1\t2\t2\t0.01\t0.04\n"))
            assertThrows(IOException.class, () -> check(genes, CLUSTERS, ROWS));
    }
}
