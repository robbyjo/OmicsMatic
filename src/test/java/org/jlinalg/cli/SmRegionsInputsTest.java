/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SmRegionsInputsTest {
    @TempDir Path directory;
    private static final String ELEMENTS = "CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\n";
    private static final String PFAM = "CHROMOSOME\tSTART\tEND\tSTRAND\tELEMENT_ID\tSEGMENT\tSYMBOL\n";
    private static final String MUTATIONS = "CHROMOSOME\tPOSITION\tREF\tALT\n";
    private static final String ONE = "1\t2\t8\tA\tS\n";
    private static final String SNV = "1\t4\tA\tC\n";
    private final List<String> warnings = new ArrayList<>();

    private Path table(String name, String text, boolean gzip) throws IOException {
        Path file = directory.resolve(name);
        if (!gzip) return Files.writeString(file, text);
        try (var output = new GZIPOutputStream(Files.newOutputStream(file))) {
            output.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private List<SmRegionsInputs.Element> read(String mutations, String elements, String regions, boolean gzip)
            throws IOException {
        Path fasta = Files.writeString(directory.resolve("synthetic.fa"), ">1\n" + "A".repeat(14) + "NAAAAA\n"
                + ">2\nTTTTTTTTTT\n>X\nGGGGGGGGGG\n>Y\nCCCCCCCCCC\n");
        warnings.clear();
        try (var reference = new SmRegionsReference(fasta)) {
            return SmRegionsInputs.read(table("mutations.tsv", mutations, gzip), table("elements.tsv", elements, gzip),
                    table("regions.tsv", regions, gzip), reference, warnings);
        }
    }

    @Test void distinctOverlapsRepeatObservationsButIdenticalSegmentsRepeatOnlyInSimulation() throws IOException {
        String elements = ELEMENTS + "1\t6\t8\tZ\tZed\n1\t2\t6\tZ\tZed\n1\t6\t8\tZ\tZed\n"
                + "1\t6\t8\tA\tAlpha\n1\t10\t10\tC\tCharlie\n1\t17\t18\tD\tDelta\n";
        String regions = PFAM + "1\t6\t14\t+\tQ\tseg\tQ1\n".repeat(2)
                + "1\t1\t3\t+\tR\tseg\tR1\n";
        String mutations = "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n"
                + "1\t8\tA\tC\ts1\n1\t6\tA\tG\ts1\n1\t2\tA\tC\ts2\n1\t6\tA\tG\ts1\n1\t10\tA\tT\ts3\n";
        var expected = read(mutations, elements, regions, false);
        assertEquals(expected, read(mutations, elements, regions, true));
        assertEquals(List.of("A", "C", "Z"), expected.stream().map(SmRegionsInputs.Element::id).toList());
        assertEquals(List.of(8, 6, 6), expected.get(0).positions());
        assertEquals(List.of(10), expected.get(1).positions());
        assertEquals(List.of(8, 6, 6, 2, 6, 6), expected.get(2).positions());
        var first = new SmRegionsInputs.Segment("1", 6, 8);
        assertEquals(List.of(first, new SmRegionsInputs.Segment("1", 2, 6), first), expected.get(2).segments());
        var region = new SmRegionsInputs.Region("Q", "Q1", 6, 14);
        assertEquals(List.of(region), expected.get(0).regions());
        assertTrue(expected.get(1).regions().isEmpty());
        assertEquals(List.of(region), expected.get(2).regions());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Duplicate element segments: 1")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Unmapped region starts: 1")));
    }

    @Test void exclusionsCountInputRowsAndReferenceCacheIsContigSpecific() throws IOException {
        String rows = "chrM\t5\tG\tA\n1\t5\tA\t-\n1\t5\t-\tG\n1\t5\tAA\tGG\n1\t5\tA\tAG\n"
                + "1\t14\tA\tC\n1\t3\tT\tG\n1\t18\tA\tC\n3\t4\tC\tG\n"
                + SNV + "2\t4\tT\tA\n2\t4\tC\tT\n";
        var result = read(MUTATIONS + rows, ELEMENTS + "1\t2\t14\tA\tS\n2\t2\t7\tB\tY\n", ELEMENTS, false);
        assertEquals(2, result.size());
        for (var gene : result) {
            assertEquals(List.of(4), gene.positions());
            assertTrue(gene.regions().isEmpty());
        }
        String message = String.join("\n", warnings);
        for (String phrase : List.of("Excluded 10 of 12", "Chromosome M: 1", "non-SNV: 4",
                "unmapped: 2", "N triplet: 1", "REF mismatch: 2", "reference assembly"))
            assertTrue(message.contains(phrase), message);
    }

    @Test void chromosomeAliasesApplyToAllInputsAndRegionsAreScopedToTheirGene() throws IOException {
        String elements = PFAM + "chr1\t2\t6\t+\tA\ts1\tS\n23\t2\t6\t-\tB\ts2\tT\nchrY\t2\t6\t+\tC\ts3\tU\n";
        String regions = ELEMENTS + "1\t3\t7\tQ\tS\nX\t4\t6\tQ\tT\n24\t5\t8\tQ\tU\n";
        var result = read(MUTATIONS + "1\t4\tA\tC\nchrX\t4\tG\tA\n24\t4\tC\tT\n", elements, regions, true);
        assertEquals(List.of("1", "X", "Y"), result.stream().map(g -> g.segments().get(0).chromosome()).toList());
        assertEquals(List.of(3, 4, 5), result.stream().map(g -> g.regions().get(0).start()).toList());
        assertTrue(warnings.isEmpty(), warnings.toString());
    }

    @Test void conflictingMappedRegionIdsFailEvenWhenOnlyTheSymbolChanges() {
        for (String extra : List.of("1\t3\t7\tQ\tS\n", "1\t4\t6\tQ\tT\n")) {
            var error = assertThrows(IOException.class, () -> read(MUTATIONS + SNV, ELEMENTS + ONE,
                    ELEMENTS + "1\t4\t6\tQ\tS\n" + extra, false));
            assertTrue(error.getMessage().contains("Conflicting region ID Q for element A"), error.getMessage());
        }
    }

    @Test void rejectBadIntervalsAndAmbiguousElementDefinitions() {
        for (String element : List.of("2\t2\t6\tA\tS\n", "1\t3\t6\tA\tX\n", "1\t0\t8\tB\tT\n",
                "1\t5\t4\tB\tT\n", "1\t3.5\t5\tB\tT\n", "1\t2\t4\t\tT\n", "1\t2\t4\tB\t\n"))
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV, ELEMENTS + ONE + element, ELEMENTS, false),
                    element);
        for (String region : List.of("1\t4\t4\tQ\tS\n", "1\t5\t4\tQ\tS\n", "1\t4\t5\tQ;S\tT\n",
                "1\t4\t5\tQ\tT;S\n", "1\t4\t5\t Q\tT\n"))
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV, ELEMENTS + ONE, ELEMENTS + region, true),
                    region);
    }

    @Test void rejectInvalidHeadersWidthsAndMutationFields() {
        for (String elements : List.of(ELEMENTS, ELEMENTS.replace("ELEMENT", "ID") + ONE,
                ELEMENTS.replace("ELEMENT", "ELEMENT_ID\tELEMENT") + "1\t2\t8\tA\tA\tS\n",
                ELEMENTS.replace("\tSYMBOL", "") + "1\t2\t8\tA\n", ELEMENTS + ONE.strip() + "\textra\n"))
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV, elements, ELEMENTS, false), elements);
        for (String mutations : List.of(MUTATIONS, MUTATIONS.replace("ALT", "REF") + SNV,
                MUTATIONS.replace("REF", "BASE") + SNV, MUTATIONS + "1\t4\tA\n", MUTATIONS + "1\t-2\tA\tC\n",
                MUTATIONS + "1\t2147483648\tA\tT\n", MUTATIONS + "1\t4\tA\tA\n", MUTATIONS + "1\t4\tA\tN\n",
                MUTATIONS + "1\t4\t\tT\n", MUTATIONS + "1\t4\tA\tG\textra\n"))
            assertThrows(IOException.class, () -> read(mutations, ELEMENTS + ONE, ELEMENTS, false), mutations);
    }

    @Test void noAdmittedMutationMeansNoResultAndMissingMappedReferenceFails() throws IOException {
        assertTrue(read(MUTATIONS + "1\t4\tT\tA\n", ELEMENTS + ONE, ELEMENTS, false).isEmpty());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("REF mismatch: 1")));
        assertThrows(IOException.class, () -> read(MUTATIONS + "3\t4\tT\tA\n",
                ELEMENTS + "3\t2\t8\tA\tS\n", ELEMENTS, false));
    }
}
