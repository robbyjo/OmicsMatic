/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class EteAlignmentTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    @Test void projectsByExactNameInProteinOrderIncludingTerminalAndInternalGaps() throws IOException {
        Path protein = Files.writeString(dir.resolve("mixed.fa"), ">B\n.mA-\n>17\nv.-f\n>A\nMTaw\n");
        Path coding = Files.writeString(dir.resolve("cds.fa"), ">A\natgact\ngcctgg\n>17\ngttttc\n>B\natggct\n");
        var aa = EteAlignment.read(protein, false, true);
        var dna = EteAlignment.read(coding, true, false);
        assertEquals("-MA-", aa.get("B"));
        assertEquals("ATGACTGCCTGG", dna.get("A"));
        Path out = dir.resolve("codon.fa");
        var totals = EteAlignment.project(aa, dna, out, warnings);
        assertEquals(Map.of("sequences", 3L, "aa_columns", 4L, "codon_columns", 12L,
                "ambiguous_codons", 0L, "output_rows", 3L), totals);
        assertEquals(">B\n---ATGGCT---\n>17\nGTT------TTC\n>A\nATGACTGCCTGG\n", Files.readString(out));
        assertEquals(List.of("B","17","A"), List.copyOf(EteAlignment.read(out, true, true).keySet()));
        assertTrue(warnings.isEmpty());
    }

    @Test void keepsAmbiguityAndCountsEachAffectedTripletOnce() throws IOException {
        Path out = dir.resolve("codon.fa");
        var totals = EteAlignment.project(Map.of("a", "X-LX"), Map.of("a", "ngcctnNNN"), out, warnings);
        assertEquals(3L, totals.get("ambiguous_codons"));
        assertEquals(">a\nNGC---CTNNNN\n", Files.readString(out));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("3 ambiguous codons"));
    }

    @Test void allStandardSenseCodonsTranslateWithoutSpecialStartRules() throws IOException {
        String codons = "GCT GCC GCA GCG TGT TGC GAT GAC GAA GAG TTT TTC GGT GGC GGA GGG CAT CAC ATT ATC ATA "
                + "AAA AAG TTA TTG CTT CTC CTA CTG ATG AAT AAC CCT CCC CCA CCG CAA CAG CGT CGC CGA CGG AGA AGG "
                + "TCT TCC TCA TCG AGT AGC ACT ACC ACA ACG GTT GTC GTA GTG TGG TAT TAC";
        String aa = "AAAACCDDEEFFGGGGHHIIIKKLLLLLLMNNPPPPQQRRRRRRSSSSSSTTTTVVVVWYY";
        assertEquals(61, aa.length());
        Path out = dir.resolve("all.fa");
        EteAlignment.project(Map.of("a", aa), Map.of("a", codons.replace(" ", "")), out, warnings);
        assertEquals(codons.replace(" ", ""), EteAlignment.read(out, true, true).get("a"));
        assertTrue(warnings.isEmpty());
    }

    @Test void proteinAndCodonMismatchIdentifiesUngappedPositionAndAlignmentColumn() {
        Path out = dir.resolve("codon.fa");
        var ex = assertThrows(IOException.class, () -> EteAlignment.project(
                Map.of("x", "M--V"), Map.of("x", "ATGGCT"), out, warnings));
        assertTrue(ex.getMessage().contains("codon 2"));
        assertTrue(ex.getMessage().contains("column 4"));
        assertFalse(Files.exists(out));
    }

    @ParameterizedTest
    @ValueSource(strings = {"TAA", "TAG", "TGA", "ATG"})
    void ambiguousProteinDoesNotExcuseDefiniteStopsOrOtherUnambiguousCodons(String triplet) {
        Path out = dir.resolve("x.fa");
        assertThrows(IOException.class, () ->
                EteAlignment.project(Map.of("x", "X"), Map.of("x", triplet), out, warnings));
        assertFalse(Files.exists(out));
    }

    @Test void matchingSizesDoNotExcuseAnIdentifierDifference() {
        Path out = dir.resolve("x.fa");
        assertThrows(IOException.class, () ->
                EteAlignment.project(Map.of("A", "M"), Map.of("a", "ATG"), out, warnings));
        assertFalse(Files.exists(out));
    }

    @ParameterizedTest
    @ValueSource(strings = {"AT", "ATGG", "ATGTAA", "A-G", "A.G", "AUG", "AT?"})
    void invalidLengthOrInvalidCodingSequenceNeverPublishesAPrefix(String invalid) {
        var aa = new LinkedHashMap<String,String>();
        aa.put("first", "F");
        aa.put("last", "M");
        Path out = dir.resolve("x.fa");
        assertThrows(IOException.class, () ->
                EteAlignment.project(aa, Map.of("first", "TTT", "last", invalid), out, warnings));
        assertFalse(Files.exists(out));
    }

    @Test void rejectsEmptyPopulationsAndUnequalAlignmentWidthsEvenForDirectCalls() {
        Path out = dir.resolve("x.fa");
        assertThrows(IOException.class, () -> EteAlignment.project(Map.of(), Map.of(), out, warnings));
        assertThrows(IOException.class, () -> EteAlignment.project(
                Map.of("x", "M-", "y", "A"), Map.of("x", "ATG", "y", "GCC"), out, warnings));
        assertFalse(Files.exists(out));
    }

    @Test void gzipMagicAndIllustrativeStudyIdentifiersArePreserved() throws IOException {
        String id = "Ocean@A_7@X.4-gene_2@d__Bacteria|p__Example";
        Path in = dir.resolve("protein.data");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(in))) {
            gzip.write((">" + id + "\r\nmfe\r\nxl\r\n").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(Map.of(id, "MFEXL"), EteAlignment.read(in, false, false));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "M\n", ">\nM\n", ">a desc\nM\n", ">a\tb\nM\n", ">a\nM\n>a\nF\n",
            ">a\n>b\nM\n", ">a\nM\n>b\n", ">a\n--\n", ">a\nM\n>b\nMA\n", ">a\nM V\n", ">a\nM*\n",
            ">a\nJ\n", ">a\nO\n", ">a\nU\n", ">a\nß\n", ">a,b\nM\n"})
    void malformedOrLossyFastaIsNotCorrectedSilently(String text) throws IOException {
        Path in = Files.writeString(dir.resolve("input.fa"), text);
        assertThrows(IOException.class, () -> EteAlignment.read(in, false, true));
    }

    @Test void rawSequenceModeRejectsBothGapCharacters() throws IOException {
        for (String text : List.of(">x\nM-G\n", ">x\nM.G\n")) {
            Path in = Files.writeString(dir.resolve("input.fa"), text);
            assertThrows(IOException.class, () -> EteAlignment.read(in, false, false));
        }
    }

    @Test void writerPreservesExistingFilesAndCleansIncompleteStages() throws IOException {
        Path file = Files.writeString(dir.resolve("input.fa"), "preserve\n");
        assertThrows(IOException.class, () -> EteAlignment.write(file, Map.of("y", "M")));
        assertEquals("preserve\n", Files.readString(file));
        assertThrows(IOException.class, () -> EteAlignment.write(dir.resolve("bad.fa"), Map.of("x\n>y", "M")));
        try (var files = Files.list(dir)) {
            assertEquals(List.of(file), files.toList());
        }
    }
}
