/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenHotmapsInputsTest {
    @TempDir Path root;
    private static final String BASIC = "#Uploaded_variation\tLocation\tSYMBOL\tConsequence\tSTRAND\tFeature";
    private static final String VEP = BASIC + "\tAmino_acids\tProtein_position\n";
    private static final String CHAIN = "chain 9 chr1 100 + 0 10 chr1 200 + 50 60 1\n10\n";
    private static final String HEADER = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position"
            + "\tReference_Allele\tTumor_Seq_Allele2\tTumor_Sample_Barcode"
            + "\tVariant_Classification\tTranscript_ID\tHGVSp_Short\n";
    private static final String ROW = "v__S__C__T__1\t1:99\tABC\tmissense_variant\t1\tENST1\tL/F\t72\n";

    private Path gzip(String name, String contents) throws IOException {
        Path path = root.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(contents.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    @Test void preservesOrderAndDuplicatesUsesIdentifierPositionAndFirstConsequence() throws IOException {
        var vep = gzip("TEST.tsv.gz", VEP + ROW
                + ROW.replace("missense_variant", "splice_region_variant,missense_variant")
                + ROW.replace("missense_variant", "missense_variant,splice_region_variant")
                    .replace("L/F", "L/A/T").replace("ENST1", "ENST2")
                + ROW + ROW.replace("L/F", "-"));
        var warnings = new ArrayList<String>();
        var maf = root.resolve("TEST.maf");
        var stats = IntogenHotmapsInputs.run(vep, gzip("chain", CHAIN), maf, warnings);
        assertEquals(5, stats.get("mutations"));
        assertEquals(4, stats.get("missense"));
        assertEquals(1, stats.get("missing_hgvsp"));
        assertTrue(warnings.get(0).contains("Amino_acids"));
        String prefix = "ABC\t1\t51\t51\tC\tT\tS\t";
        String normal = prefix + "Missense_Mutation\tENST1\tp.L72F\n";
        assertEquals(HEADER + normal + prefix + "splice_region_variant\tENST1\t.\n"
                + prefix + "Missense_Mutation\tENST2\tp.L72A\n" + normal
                + prefix + "Missense_Mutation\tENST1\t.\n", Files.readString(maf));
    }

    @Test void allowsAbsentProteinAnnotationsAndReportsNoMissense() throws IOException {
        var chain = Files.writeString(root.resolve("chain"), CHAIN);
        String input = BASIC + "\n" + ROW.replace("\tL/F\t72", "");
        var vep = Files.writeString(root.resolve("test"), input);
        var warnings = new ArrayList<String>();
        var maf = root.resolve("out.maf");
        var stats = IntogenHotmapsInputs.run(vep, chain, maf, warnings);
        assertEquals(1, stats.get("missing_hgvsp"));
        assertTrue(Files.readString(maf).endsWith("ENST1\t.\n"));
        Files.writeString(vep, input.replace("missense_variant", "synonymous_variant"));
        warnings.clear();
        stats = IntogenHotmapsInputs.run(vep, chain, root.resolve("other.maf"), warnings);
        assertEquals(0, stats.get("missense"));
        assertTrue(warnings.get(0).contains("No missense"));
    }

    @Test void dropsComplexAllelesAndMissingOrAmbiguousLiftsButRetainsSourceFields() throws IOException {
        var chain = Files.writeString(root.resolve("chain"), CHAIN
                + "\nchain 1 chr1 100 + 0 2 chr2 500 + 20 22 2\n2\n"
                + "\nchain 3 chr1 100 + 10 20 chr2 500 - 30 40 3\n10\n");
        var vep = Files.writeString(root.resolve("test"), VEP + ROW
                + ROW.replace("__1\t", "__21\t") + ROW.replace("1:99", "3:99")
                + ROW.replace("__C__", "__N__") + ROW.replace("__C__", "__-__")
                + ROW.replace("__C__T__", "__AC__TA__") + ROW.replace("__T__", "__t__")
                + ROW.replace("__1\t", "__11\t").replace("\t1\t", "\t-1\t"));
        var warnings = new ArrayList<String>();
        var maf = root.resolve("out.maf");
        var stats = IntogenHotmapsInputs.run(vep, chain, maf, warnings);
        assertEquals(8, stats.get("input_rows"));
        assertEquals(7, stats.get("skipped"));
        assertEquals(3, stats.get("unmapped"));
        assertEquals(4, stats.get("unsupported"));
        assertEquals(1, stats.get("reverse"));
        assertEquals(1, stats.get("cross_chromosome"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("original chromosome and alleles")));
        assertEquals(HEADER + "ABC\t1\t470\t470\tC\tT\tS\tMissense_Mutation\tENST1\tp.L72F\n",
                Files.readString(maf));
    }

    @Test void rejectsMalformedRecordsWrongChainAndExistingOutput() throws IOException {
        var chain = Files.writeString(root.resolve("chain"), CHAIN);
        int i = 0;
        for (String body : List.of("", "bad\n", ROW.replace("v__", ""), ROW.replace("1:99", "chr1:99"),
                ROW.replace("__1\t", "__0\t"), ROW.replace("__1\t", "__101\t"),
                ROW.replace("__1\t", "__45\t"), ROW.replace("__T__", "__-__"))) {
            var vep = Files.writeString(root.resolve("test"), VEP + body);
            Path maf = root.resolve("failed" + i++);
            assertThrows(IOException.class, () -> IntogenHotmapsInputs.run(vep, chain, maf, new ArrayList<>()), body);
        }
        var vep = Files.writeString(root.resolve("test"), VEP + ROW);
        var existing = Files.writeString(root.resolve("keep.maf"), "keep");
        assertThrows(FileAlreadyExistsException.class, () ->
                IntogenHotmapsInputs.run(vep, chain, existing, new ArrayList<>()));
        assertEquals("keep", Files.readString(existing));
        Files.writeString(chain, "chain 1 chr1 249250621 + 0 1 chr1 248956422 + 0 1 1\n1\n");
        assertTrue(assertThrows(IOException.class, () ->
                IntogenHotmapsInputs.run(vep, chain, root.resolve("out.maf"), new ArrayList<>()))
                .getMessage().contains("hg38ToHg19"));
    }
}
