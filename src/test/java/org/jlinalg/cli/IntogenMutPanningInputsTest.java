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

class IntogenMutPanningInputsTest {
    @TempDir Path root;
    private static final String VEP = "#Uploaded_variation\tLocation\tSYMBOL\tConsequence\tSTRAND\n";
    private static final String CHAIN = "chain 9 chr1 100 + 0 10 chr1 200 + 50 60 1\n10\n";
    private static final String HEADER = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tStrand"
            + "\tVariant_Classification\tVariant_Type\tReference_Allele\tTumor_Seq_Allele1"
            + "\tTumor_Seq_Allele2\tTumor_Sample_Barcode\n";

    private Path gzip(String name, String contents) throws IOException {
        Path path = root.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(contents.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private static String row(String sample, String ref, String alt, int position) {
        return "v__" + sample + "__" + ref + "__" + alt + "__" + position
                + "\t1:99\tABC\tcoding_sequence_variant\t1\n";
    }

    @Test void gzipFirstBaseOnlyAndAllSamplesInFirstSeenOrder() throws IOException {
        var vep = gzip("SKIN.parsed.vep.gz", VEP + row("Z", "AAAA", "TTTT", 3)
                + row("B", "C", "T", 1) + row("D", "AC", "G", 2)
                + row("A", "CC", "TA", 2) + row("B", "ACG", "GAA", 10)
                + row("B", "-", "CCC", 4) + row("A", "GTT", "-", 5));
        var warnings = new ArrayList<String>();
        var stats = IntogenMutPanningInputs.run(vep, gzip("chain", CHAIN), root, warnings);
        assertEquals(7, stats.get("input_rows"));
        assertEquals(5, stats.get("mutations"));
        assertEquals(2, stats.get("unsupported"));
        assertEquals(4, stats.get("samples"));
        assertTrue(warnings.get(0).contains("Skipped 2"));
        assertEquals("ID\tSample\tCohort\n0\tZ\tSKIN\n1\tB\tSKIN\n2\tD\tSKIN\n3\tA\tSKIN\n",
                Files.readString(root.resolve("samples.tsv")));
        assertEquals(HEADER
                + "ABC\t1\t51\t51\t1\tcoding_sequence_variant\tSNP\tC\tC\tT\tB\n"
                + "ABC\t1\t52\t53\t1\tcoding_sequence_variant\tDNP\tCC\tCC\tTA\tA\n"
                + "ABC\t1\t60\t62\t1\tcoding_sequence_variant\tTNP\tACG\tACG\tGAA\tB\n"
                + "ABC\t1\t54\t55\t1\tcoding_sequence_variant\tINS\t-\t-\tCCC\tB\n"
                + "ABC\t1\t55\t57\t1\tcoding_sequence_variant\tDEL\tGTT\tGTT\t-\tA\n",
                Files.readString(root.resolve("mutations.maf")));
    }

    @Test void dropsMissingAndAmbiguousButPreservesReverseCrossChromosomeFields() throws IOException {
        var chain = Files.writeString(root.resolve("chain"), CHAIN
                + "\nchain 1 chr1 100 + 0 2 chr2 500 + 20 22 2\n2\n"
                + "\nchain 3 chr1 100 + 10 20 chr2 500 - 30 40 3\n10\n");
        var vep = Files.writeString(root.resolve("LIVER.vep"), VEP + row("ambiguous", "A", "T", 1)
                + row("gap", "A", "T", 21) + row("absent", "A", "T", 1).replace("1:99", "3:99")
                + row("kept", "AC", "TT", 11).replace("\t1\n", "\t-1\n"));
        var warnings = new ArrayList<String>();
        var stats = IntogenMutPanningInputs.run(vep, chain, root, warnings);
        assertEquals(3, stats.get("unmapped"));
        assertEquals(1, stats.get("reverse"));
        assertEquals(1, stats.get("cross_chromosome"));
        assertEquals(4, stats.get("samples"));
        assertEquals(HEADER + "ABC\t1\t470\t471\t-1\tcoding_sequence_variant\tDNP\tAC\tAC\tTT\tkept\n",
                Files.readString(root.resolve("mutations.maf")));
        assertTrue(warnings.get(0).contains("nonunique"));
        assertTrue(warnings.get(1).contains("original chromosome, strand and alleles"));
    }

    @Test void rejectsReservedCohortDelimiter() throws IOException {
        var vep = Files.writeString(root.resolve("GROUP_1.tsv"), VEP + row("S", "C", "T", 1));
        var chain = Files.writeString(root.resolve("chain"), CHAIN);
        assertTrue(assertThrows(IOException.class, () ->
                IntogenMutPanningInputs.run(vep, chain, root, new ArrayList<>())).getMessage().contains("underscores"));
        assertFalse(Files.exists(root.resolve("mutations.maf")));
    }

    @Test void rejectsMalformedRecordsEmptyResultsAndWrongChainDirection() throws IOException {
        String valid = row("A", "C", "T", 1);
        var chain = Files.writeString(root.resolve("chain"), CHAIN);
        int i = 0;
        for (String body : List.of("", "bad\n", valid.replace("v__", ""), row("", "A", "T", 1),
                valid.replace("1:99", "chr1:99"), valid.replace("\t1\n", "\t0\n"),
                row("A", "T", "T", 1), row("A", "-", "-", 1), row("A", "A", "T", 0),
                row("A", "C", "T", 101), row("A", "A", "T", 45), row("A", "TT", "C", 1))) {
            var vep = Files.writeString(root.resolve("test"), VEP + body);
            var products = Files.createDirectory(root.resolve("failed" + i++));
            assertThrows(IOException.class, () -> IntogenMutPanningInputs.run(vep, chain, products, new ArrayList<>()), body);
        }
        Files.writeString(chain, "chain 1 chr1 249250621 + 0 1 chr1 248956422 + 0 1 1\n1\n");
        var vep = Files.writeString(root.resolve("test"), VEP + valid);
        assertTrue(assertThrows(IOException.class, () ->
                IntogenMutPanningInputs.run(vep, chain, root, new ArrayList<>())).getMessage().contains("hg38ToHg19"));
    }
}
