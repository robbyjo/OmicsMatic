/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BcfMergeMetricsTest {
    @TempDir Path dir;

    @Test void heterozygosityUsesOnlyCompleteDiploidsInInputOrder() throws Exception {
        var metrics = new BcfMergeMetrics(List.of("Z", "A", "H"));
        var alts = List.of("C", "G");
        metrics.add("A", alts, List.of("1/2", "0/0", "1"));
        metrics.add("A", alts, List.of("1|0", "2|2", "0"));
        metrics.add("A", alts, List.of("1/1", "1/.", "."));
        metrics.add("A", alts, List.of("./.", ".|.", ".|2"));
        metrics.write(dir);
        assertEquals(List.of(
                "sample\tcalled_diploid\theterozygous\theterozygosity\tcalled_haploid\tpartial\tmissing",
                "Z\t3\t2\t0.6666666666666666\t0\t0\t1",
                "A\t2\t0\t0.0\t0\t1\t1",
                "H\t0\t0\tNA\t2\t1\t1"), Files.readAllLines(dir.resolve("heterozygosity.tsv")));
    }

    @Test void siteClassesUseObservedAllelesAndCountEachRecordOnce() throws Exception {
        var metrics = new BcfMergeMetrics(List.of("A", "B"));
        var alts = List.of("G", "AT");
        metrics.add("A", alts, List.of("0/1", "1/1"));  // Unused indel
        metrics.add("A", alts, List.of("./2", "./."));  // Partial establishes indel
        metrics.add("A", alts, List.of("1/1", "2"));    // Both classes across samples
        metrics.add("A", alts, List.of("0/.", "0/0"));
        metrics.add("A", alts, List.of(".|.", "."));
        metrics.add("GT", List.of("G"), List.of("0/1", "1|1"));
        metrics.write(dir);
        assertEquals(List.of(
                "sites\tobserved_nonref\tsnv\tindel\tmixed\treference_only\tno_called_alleles\tsites_with_partial\tsites_with_missing",
                "6\t4\t1\t2\t1\t1\t1\t2\t2"), Files.readAllLines(dir.resolve("variant-counts.tsv")));
    }

    @Test void multiallelicIndexesAreParsedAsNumbers() throws Exception {
        var metrics = new BcfMergeMetrics(List.of("A"));
        metrics.add("G", List.of("C", "A", "T", "GC", "GA", "GT", "GAA", "GAC", "GAG", "GAT"), List.of("10|10"));
        metrics.write(dir);
        assertEquals("1\t1\t0\t1\t0\t0\t0\t0\t0", Files.readAllLines(dir.resolve("variant-counts.tsv")).get(1));
        assertEquals("A\t1\t0\t0.0\t0\t0\t0", Files.readAllLines(dir.resolve("heterozygosity.tsv")).get(1));
    }

    @Test void noSitesLeavesFractionsUndefinedAndCountsZero() throws Exception {
        var metrics = new BcfMergeMetrics(List.of("A"));
        assertThrows(IllegalArgumentException.class, () -> metrics.add("A", List.of("G"), List.of()));
        metrics.write(dir);
        assertEquals("A\t0\t0\tNA\t0\t0\t0", Files.readAllLines(dir.resolve("heterozygosity.tsv")).get(1));
        assertEquals("0\t0\t0\t0\t0\t0\t0\t0\t0", Files.readAllLines(dir.resolve("variant-counts.tsv")).get(1));
    }
}
