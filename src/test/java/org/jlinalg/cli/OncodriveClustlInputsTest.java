/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.OncodriveClustlInputs.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class OncodriveClustlInputsTest {
    @TempDir Path root;
    private static final String HEADER = "CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\n";
    private static final String STRANDED = HEADER.stripTrailing() + "\tSTRAND\n";
    private static final String MUTATIONS = "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n";
    private static final String REGION = "1\t25\t30\tE1\tAlpha\n";
    private static final String SNV = "1\t25\tG\tT\ts1\n";
    private final List<String> warnings = new ArrayList<>();

    private List<Gene> read(String variants, String intervals) throws IOException {
        warnings.clear();
        var regions = root.resolve("regions.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(regions))) {
            gzip.write(intervals.getBytes(StandardCharsets.UTF_8));
        }
        return OncodriveClustlInputs.read(Files.writeString(root.resolve("mutations.tsv"), variants), regions, warnings);
    }

    @Test void exonOffsetsAscendOnNegativeStrandAndBothEndpointsMap() throws IOException {
        var genes = read(MUTATIONS + "1\t80\tT\tC\ts3\n" + SNV.repeat(2)
                        + "1\t78\tA\tG\ts3\n1\t30\tC\tT\ts4\n",
                STRANDED + "1\t78\t80\tE1\tAlpha\t-\n1\t25\t30\tE1\tAlpha\t-\n");
        var gene = genes.get(0);
        assertEquals("-", gene.strand());
        assertEquals(9, gene.length());
        assertArrayEquals(new int[]{0, 6}, gene.exonStarts());
        assertEquals(new Exon(25, 30, 0), gene.exon(5));
        assertEquals(new Exon(78, 80, 6), gene.exon(6));
        assertEquals(List.of(new Hit(8, "s3", 'T'), new Hit(0, "s1", 'G'), new Hit(0, "s1", 'G'),
                new Hit(6, "s3", 'A'), new Hit(5, "s4", 'C')), gene.hits());
        assertEquals(List.of(80, 25, 25, 78, 30), gene.hits().stream().map(h -> gene.genomic(h.offset())).toList());
        assertThrows(IndexOutOfBoundsException.class, () -> gene.genomic(-1));
        assertThrows(IndexOutOfBoundsException.class, () -> gene.genomic(9));
        assertTrue(warnings.isEmpty());
    }

    @Test void sortsByCombinedKeyRetainsEmptyGenesAndMapsOncePerOverlappingGene() throws IOException {
        var genes = read(MUTATIONS + SNV, HEADER + REGION.repeat(2) + "1\t25\t30\tE7\tAlpha-1\n"
                + "1\t22\t25\tE6\tBeta\n1\t31\t37\tE0\tZeta\n");
        assertEquals(List.of("E7", "E1", "E6", "E0"), genes.stream().map(Gene::id).toList());
        assertEquals(List.of(1, 1, 1, 0), genes.stream().map(g -> g.hits().size()).toList());
        assertEquals(3, genes.get(2).hits().get(0).offset());
        assertEquals(6, genes.get(1).length());
        assertEquals("+", genes.get(0).strand());
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("1 duplicate"));
    }

    @Test void countsOmissionsAndKeepsChromosomeNamesExact() throws IOException {
        var genes = read(MUTATIONS + SNV + "chr1\t25\tG\tT\ts1\n1\t31\tA\tT\ts1\n1\t12\tC\tG\ts3\n"
                        + "1\t26\tG\t-\ts4\n1\t26\t-\tA\ts5\n1\t26\tAC\tTG\ts6\n1\t25\tG\tG\ts7\n",
                HEADER + REGION + "1\t12\t12\tE3\tBeta\nMT\t10\t12\tE4\tGamma\n");
        assertEquals(1, genes.size());
        assertEquals(List.of(new Hit(0, "s1", 'G')), genes.get(0).hits());
        assertEquals(4, warnings.size());
        for (String detail : List.of("1 single-base", "1 MT", "4 mutation rows", "Unmapped substitutions: 3"))
            assertTrue(warnings.stream().anyMatch(s -> s.contains(detail)), detail);
    }

    @Test void rejectsAmbiguousElementAssignmentsAndOverlapsWithinGene() {
        for (String row : List.of("1\t30\t35\tE1\tAlpha\t+", "1\t20\t40\tE1\tAlpha\t+",
                "1\t25\t30\tE1\tAlpha\t-", "2\t35\t36\tE1\tAlpha\t+",
                "1\t35\t36\tE1\tBeta\t+", "1\t35\t36\tE2\tAlpha\t+")) {
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV,
                    STRANDED + "1\t25\t30\tE1\tAlpha\t+\n" + row + "\n"), row);
        }
    }

    @Test void rejectsEmptyOrMalformedRegions() {
        for (String text : List.of(HEADER, HEADER + "MT\t3\t8\tE3\tAlpha\n", HEADER + "1\t7\t7\tE3\tAlpha\n",
                HEADER.replace("SYMBOL", "NAME") + REGION, HEADER.replace("END", "START") + REGION,
                HEADER + "1\t9\t8\tE3\tAlpha\n", HEADER + "1\t0\t2\tE3\tAlpha\n",
                HEADER + "1\t8\t9\tE3\tA//B\n", STRANDED + "1\t8\t9\tE3\tA\t?\n"))
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV, text), text);
    }

    @Test void rejectsMissingSampleInvalidBaseAndBadCoordinates() {
        for (String text : List.of(MUTATIONS, MUTATIONS.replace("SAMPLE", "ID") + SNV,
                MUTATIONS + "1\t25\tG\tA\n", MUTATIONS + "1\t25\tG\tA\t\n", MUTATIONS + "1\t25\tG\tN\ts1\n",
                MUTATIONS + "1\t0\tC\tT\ts1\n", MUTATIONS + "1\t2.5\tC\tT\ts1\n"))
            assertThrows(IOException.class, () -> read(text, HEADER + REGION), text);
    }
}
