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

class IntogenCbaseInputsTest {
    @TempDir Path root;
    private static final String VEP = "#Uploaded_variation\tLocation\tSYMBOL\tConsequence\n";
    private static final String RAW = "Gene\tmut_eff\tmut_nuc\tcontext\n";

    private Path text(String name, String data) throws IOException {
        return Files.writeString(root.resolve(name), data);
    }

    private static String row(String ref, String alt, int pos, String consequence) {
        return "s__v__" + ref + "__" + alt + "__" + pos + "\t1:999\tGENE\t" + consequence + "\n";
    }

    @Test void allTripletsUseUserOrderAndUploadedPosition() throws IOException {
        String bases = "ACGT";
        var seq = new StringBuilder();
        var input = new StringBuilder(VEP);
        var expected = new StringBuilder(RAW);
        int n = 0;
        for (char left : bases.toCharArray()) for (char center : bases.toCharArray())
            for (char right : bases.toCharArray()) {
                String alt = center == 'A' ? "G" : "A";
                input.append(row("" + center, alt, seq.length() + 2, "missense_variant"));
                seq.append(left).append(center).append(right);
                expected.append("GENE\tmissense\t").append(alt).append('\t').append(n++).append('\n');
            }
        var fasta = text("hg38.fa", ">chr1\n" + seq + "\n");
        var destination = root.resolve("mutations.tsv");
        var warnings = new ArrayList<String>();
        assertEquals(64, IntogenCbaseInputs.prepare(text("parsed.tsv", input.toString()), fasta, destination, warnings));
        assertEquals(expected.toString(), Files.readString(destination));
        assertEquals(64, IntogenCbaseInputs.validate(destination));
        assertTrue(warnings.isEmpty());
        assertFalse(Files.exists(root.resolve("hg38.fa.fai")));
    }

    @Test void everyConsequenceGroupAndRepeatedRowsKeepOrder() throws IOException {
        var input = new StringBuilder(VEP);
        var expected = new StringBuilder(RAW);
        int rows = 0;
        for (String group : List.of(
                "missense missense_variant coding_sequence_variant conservative_missense_variant rare_amino_acid_variant",
                "nonsense stop_gained stop_lost", "coding-synon synonymous_variant stop_retained_variant",
                "intron transcript_amplification intron_variant INTRAGENIC intragenic_variant",
                "utr-3 3_prime_UTR_variant", "utr-5 5_prime_UTR_variant 5_prime_UTR_premature_start_codon_gain_variant",
                "IGR TF_binding_site_variant regulatory_region_variant regulatory_region intergenic_variant intergenic_region intergenic_region")) {
            String[] terms = group.split(" ");
            for (int i = 1; i < terms.length; i++) {
                input.append(row("C", "T", 2, terms[i]));
                expected.append("GENE\t").append(terms[0]).append("\tT\t6\n");
                rows++;
            }
        }
        Path file = root.resolve("parsed.tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(input.toString().getBytes(StandardCharsets.UTF_8));
        }
        var destination = root.resolve("mutations.tsv");
        assertEquals(rows, IntogenCbaseInputs.prepare(file, text("ref.fa", ">1\nacg\n"), destination, new ArrayList<>()));
        assertEquals(expected.toString(), Files.readString(destination));
        assertEquals(rows, IntogenCbaseInputs.validate(destination));
    }

    @Test void skipsUnmappedTermsOtherAllelesAndAmbiguousContexts() throws IOException {
        String vep = VEP + row("C", "T", 2, "missense_variant&intron_variant")
                + row("AC", "T", 2, "intron_variant") + row("C", "t", 2, "stop_gained")
                + row("G", "A", 3, "stop_lost") + row("C", "T", 2, "stop_gained");
        var warnings = new ArrayList<String>();
        var destination = root.resolve("out");
        assertEquals(1, IntogenCbaseInputs.prepare(text("vep", vep), text("ref.fa", ">1\nACGN\n"), destination, warnings));
        assertEquals(RAW + "GENE\tnonsense\tT\t6\n", Files.readString(destination));
        assertEquals(3, warnings.size());
        assertTrue(warnings.get(1).contains("Skipped 2"));
    }

    @Test void rejectsReferenceMismatchAndMalformedVariants() throws IOException {
        var fasta = text("ref.fa", ">1\nACG\n");
        var mismatch = text("bad-ref", VEP + row("T", "A", 2, "stop_gained"));
        var error = assertThrows(IOException.class, () ->
                IntogenCbaseInputs.prepare(mismatch, fasta, root.resolve("out"), new ArrayList<>()));
        assertTrue(error.getMessage().contains("REF mismatch"));
        int index = 0;
        for (String line : List.of("bad\t1:2\tGENE\tstop_lost\n", row("C", "C", 2, "stop_gained"),
                row("C", "A", 1, "stop_gained"), row("C", "A", 2, "stop_gained").replace("GENE", "-"),
                row("C", "A", 2, "unmapped"))) {
            var file = text("bad", VEP + line);
            var dest = root.resolve("failed-" + index++);
            assertThrows(IOException.class, () -> IntogenCbaseInputs.prepare(file, fasta, dest, new ArrayList<>()));
        }
    }

    @Test void rejectsInvalidRawTablesBeforeOriginalReader() throws IOException {
        String valid = "G\tmissense\tA\t63";
        assertEquals(1, IntogenCbaseInputs.validate(text("raw", RAW + valid)));
        for (String body : List.of("", "\n", valid + "\textra", "\tmissense\tA\t63", "a b\tmissense\tA\t63",
                "\"G\"\tmissense\tA\t63", "G\tbad\tA\t63", "G\tmissense\tT\t63", "G\tmissense\ta\t63",
                "G\tmissense\tC\t-1", "G\tmissense\tC\t64", "G\tmissense\tC\t+2", "G\tmissense\tC\t2.0")) {
            Path input = text("raw", RAW + body);
            assertThrows(IOException.class, () -> IntogenCbaseInputs.validate(input), body);
        }
        assertThrows(IOException.class, () -> IntogenCbaseInputs.validate(text("raw", VEP + valid)));
    }

    @Test void choosesModelAtBothInclusiveBoundaries() {
        assertEquals(2, IntogenCbaseInputs.model(11999));
        assertEquals(4, IntogenCbaseInputs.model(12000));
        assertEquals(4, IntogenCbaseInputs.model(65000));
        assertEquals(6, IntogenCbaseInputs.model(65001));
        assertThrows(IllegalArgumentException.class, () -> IntogenCbaseInputs.model(-1));
    }
}
