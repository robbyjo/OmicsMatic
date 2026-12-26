/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndexCreator;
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
import org.jlinalg.cli.OncodriveFmlInputs.*;
import static org.junit.jupiter.api.Assertions.*;

class OncodriveFmlInputsTest {
    @TempDir Path root;
    private final List<String> warnings = new ArrayList<>();
    private static final String ELEMENTS = "CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\n";
    private static final String MUTATIONS = "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n";
    private static final String SEGMENT = "1\t2\t8\tE1\tAlpha\n";
    private static final String SNV = "1\t5\tA\tT\ts1\n";
    private static final Gene GENE = new Gene("E1", "Alpha", "1",
            List.of(new Segment(6, 8), new Segment(2, 6), new Segment(6, 8)), List.of());

    private Path gzip(String name, String text) throws IOException {
        Path file = root.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private List<Gene> read(String mutations, String elements) throws IOException {
        warnings.clear();
        return OncodriveFmlInputs.read(gzip("variants.tsv.gz", mutations),
                Files.writeString(root.resolve("elements.tsv"), elements), warnings);
    }

    @Test void inclusiveMappingCountsDistinctIntervalsAndAllOriginalObservations() throws IOException {
        String elements = "CHROMOSOME\tSTART\tEND\tSTRAND\tELEMENT_ID\tSEGMENT\tSYMBOL\n"
                + "chr1\t6\t8\t+\tZ\tseg1\tZeta\n1\t2\t6\t+\tZ\tseg2\tZeta\n"
                + "1\t6\t8\t+\tZ\tseg3\tZeta\n1\t6\t8\t-\tA\tseg4\tAlpha\n"
                + "chrX\t2\t3\t+\tB\tseg5\tBeta\n1\t14\t14\t+\tC\tseg6\tGamma\n";
        String mutations = MUTATIONS + "1\t8\tT\tG\ts1\n" + "chr1\t6\tC\tT\ts2\n".repeat(2)
                + "1\t2\tCG\tTA\ts3\n23\t3\tG\tA\ts1\n1\t12\tT\tG\ts4\n";
        var genes = read(mutations, elements);
        assertEquals(List.of("A", "B", "Z"), genes.stream().map(Gene::id).toList());
        assertEquals("X", genes.get(1).chromosome());
        assertEquals("Zeta", genes.get(2).symbol());
        assertEquals(GENE.segments(), genes.get(2).segments());
        assertEquals(List.of(8, 6, 6), genes.get(0).mutations().stream().map(Variant::position).toList());
        assertEquals(List.of(8, 6, 6, 6, 6, 2), genes.get(2).mutations().stream().map(Variant::position).toList());
        assertEquals(new Variant(2, "CG", "TA", "s3"), genes.get(2).mutations().get(5));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Duplicate element segments: 1")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Unmapped mutations: 1")));
    }

    @Test void maxSizeOnlyFiltersNormalizedIndelsAndMappingUsesTheirFirstBase() throws IOException {
        String good = "C".repeat(20), longRef = "T".repeat(21), longAlt = "G".repeat(21);
        var genes = read(MUTATIONS + "1\t2\t-\t" + good + "\ts1\n1\t8\t" + good + "\t-\ts2\n"
                + "1\t8\t" + longRef + "\t" + longAlt + "\ts3\n1\t5\t-\t" + longAlt + "\ts4\n"
                + "1\t5\t" + longRef + "\t-\ts5\n", ELEMENTS + SEGMENT);
        assertEquals(List.of(new Variant(2, "-", good, "s1"), new Variant(8, good, "-", "s2"),
                new Variant(8, longRef, longAlt, "s3")), genes.get(0).mutations());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("2 indels longer")));
    }

    @Test void malformedOrAmbiguousMutationAndElementInputsFail() {
        for (String text : List.of(MUTATIONS, MUTATIONS.replace("SAMPLE", "ID") + SNV,
                MUTATIONS.replace("REF", "ALT") + SNV, MUTATIONS + "1\t2\tA\tCT\ts1\n",
                MUTATIONS + "1\t2\t-\t-\ts1\n", MUTATIONS + "1\t2\tAN\tCA\ts1\n",
                MUTATIONS + "1\t2\tA\tG\t\n", MUTATIONS + "1\t2\tA\tG\n", MUTATIONS + "1\t0\tA\tG\ts1\n"))
            assertThrows(IOException.class, () -> read(text, ELEMENTS + SEGMENT), text);
        for (String text : List.of(ELEMENTS, ELEMENTS.replace("SYMBOL", "NAME") + SEGMENT,
                ELEMENTS.replace("ELEMENT", "ELEMENT\tELEMENT_ID") + "1\t2\t8\tE1\tE1\tAlpha\n",
                ELEMENTS + SEGMENT + "2\t2\t8\tE1\tAlpha\n", ELEMENTS + SEGMENT + "1\t2\t8\tE1\tBeta\n",
                ELEMENTS + "1\t8\t2\tE1\tAlpha\n", ELEMENTS + "1\t2\t8\tE1\t\n"))
            assertThrows(IOException.class, () -> read(MUTATIONS + SNV, text), text);
    }

    private record Point(String getContig, int getStart, int getEnd) implements Feature {}

    private Path indexed(String name, String text, int format) throws IOException {
        Path file = root.resolve(name);
        var index = new TabixIndexCreator(new TabixFormat(format, 1, 2, 2, '#', 0));
        try (var out = new BlockCompressedOutputStream(file.toFile())) {
            for (String line : text.lines().toList()) {
                String[] fields = line.split("\t");
                int pos = Integer.parseInt(fields[1]);
                index.addFeature(new Point(fields[0], pos, pos), out.getFilePointer());
                out.write((line + "\n").getBytes(StandardCharsets.UTF_8));
            }
            index.finalizeIndex(out.getFilePointer()).write(root.resolve(name + ".tbi"));
        }
        return file;
    }

    private Map<Integer,List<Score>> scores(Path file, Gene gene) throws IOException {
        warnings.clear();
        Path fasta = Files.writeString(root.resolve("ref.fa"), ">1\nACGTACGTACGT\n");
        try (var reference = new SmRegionsReference(fasta); var input = new OncodriveFmlInputs(file)) {
            return input.scores(gene, reference, warnings);
        }
    }

    @Test void tabixAndBothFallbacksKeepClosedEndpointsAndOriginalBackgroundMultiplicity() throws IOException {
        String data = "1\t1\tA\tC\t111\n1\t2\tC\tT\t2\n1\t4\tT\t.\t-4.5\n"
                + "1\t6\tC\tG\t1e1\n1\t6\tC\tG\t12\n1\t8\tA\tC\t8\n1\t9\tA\tC\t999\n2\t3\tG\tT\t3\n";
        for (Path file : List.of(Files.writeString(root.resolve("plain"), data),
                gzip("compressed", data), indexed("scores.tsv.gz", data, 0))) {
            var byPos = scores(file, GENE);
            assertEquals(List.of(6, 8, 2, 4), List.copyOf(byPos.keySet()), file.toString());
            assertEquals(List.of(10., 12., 10., 12., 10., 12.), byPos.get(6).stream().map(Score::value).toList());
            assertEquals(List.of(new Score('C', 'T', 2, "ACG>T")), byPos.get(2));
            assertEquals(List.of('A', 'C', 'G'), byPos.get(4).stream().map(Score::alt).toList());
            assertEquals(-4.5, byPos.get(4).get(0).value());
            var mismatched = new Score('A', 'C', 8, "GTA>C");
            assertEquals(List.of(mismatched, mismatched), byPos.get(8));
            assertTrue(warnings.stream().anyMatch(s -> s.contains("2 background REF mismatches")));
            var singleton = new Gene("B", "Beta", "1", List.of(new Segment(2, 2)), List.of());
            assertEquals(List.of(2), List.copyOf(scores(file, singleton).keySet()));
            assertTrue(warnings.isEmpty());
        }
    }

    @Test void rejectMalformedScoresOnEitherPathAndNeverFallBackOnAnIncompatibleIndex() throws IOException {
        for (String line : List.of("chr\tposition\tref\talt\tscore", "1\t0\tA\tG\t1", "1\t2\tC\tC\t5",
                "1\t2\tC\tGT\t6", "1\t2\tN\tG\t7", "1\t2\tC\tG", "1\t2\tC\tT\t5\textra",
                "1\t2\tC\tG\t", "1\t2\tC\tT\tNaN", "1\t2\tC\tG\t1e309", "1\t2\tC\tG\tInfinity"))
            assertThrows(IOException.class, () -> scores(gzip("bad.gz", line + "\n"), GENE), line);
        var malformed = indexed("malformed.gz", "1\t2\tC\tT\tNaN\n", 0);
        assertThrows(IOException.class, () -> scores(malformed, GENE));
        var wrongIndex = indexed("coordinates.gz", "1\t2\tC\tT\t3\n", TabixFormat.ZERO_BASED);
        assertThrows(IOException.class, () -> scores(wrongIndex, GENE));
        assertThrows(IOException.class, () -> scores(Files.writeString(root.resolve("empty"), ""), GENE));
    }

    @Test void compressedInputCannotBypassTheUnindexedLimit() throws IOException {
        var large = gzip("many.gz", "1\t2\tC\tT\t1\n".repeat(250_001));
        var failure = assertThrows(IOException.class, () -> scores(large, GENE));
        assertTrue(failure.getMessage().contains("tabix -s 1 -b 2 -e 2"), failure.getMessage());
    }
}
