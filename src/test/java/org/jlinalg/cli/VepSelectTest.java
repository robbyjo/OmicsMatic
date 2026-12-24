/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VepSelectTest {
    @TempDir Path dir;
    private static final String CORE = "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM";
    private static final String TAGS = CORE + "|CANONICAL|MANE_SELECT";
    private static final String MAP = "gene\ttranscript\tpriority\n";
    private static final String C = "C|missense_variant|G|Transcript|T1|protein_coding|1";

    private Path vcf(String schema, String records) throws IOException {
        String body = "##fileformat=VCFv4.2\n##VEP=\"v105\"\n"
                + "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: " + schema + "\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + records;
        return Files.writeString(Files.createTempFile(dir, "input-", ".vcf"), body);
    }

    private static String row(int pos, String alts, String... annotations) {
        return "1\t" + pos + "\t.\tA\t" + alts + "\t.\tPASS\t"
                + (annotations.length == 0 ? "." : "CSQ=" + String.join(",", annotations)) + "\n";
    }

    private Path run(int expected, String policy, Path input, String... extra) {
        Path out = dir.resolve("out-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("--select", policy, "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, VepToolsCli.run(args.toArray(String[]::new), log, log),
                    () -> bytes.toString(StandardCharsets.UTF_8));
        }
        if (expected == 0) {
            assertTrue(Files.isRegularFile(out.resolve("selected.tsv")));
            assertTrue(Files.isRegularFile(out.resolve("audit.tsv")));
        } else {
            assertFalse(Files.exists(out.resolve("selected.tsv")));
            assertFalse(Files.exists(out.resolve("audit.tsv")));
        }
        return out;
    }

    private static List<String> column(Path out, String name) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve("selected.tsv"));
        int i = Arrays.asList(lines.get(0).split("\t", -1)).indexOf(name);
        assertTrue(i >= 0, () -> "Missing column " + name);
        return lines.stream().skip(1).map(line -> line.split("\t", -1)[i]).toList();
    }

    @Test void compressedInputPreservesEveryEligibleRecordAndAuditsMissingAlleles() throws IOException {
        String both = "G|splice_region_variant|H|Transcript|T2|protein_coding|2|YES|NM_002.1";
        String mane = "G|stop_gained|H|Transcript|T3|protein_coding|2||NM_003.1";
        Path input = vcf(TAGS, row(1, "C,G", C + "|YES|NA", both, mane,
                "C|intron_variant|G|Transcript|T4|lncRNA|1|YES|NM_004.1",
                "C|regulatory_region_variant|G|RegulatoryFeature|R1|protein_coding|1|YES|NM_005.1",
                C + "||.", C + "||") + row(2, "C,G"));
        Path gzip = dir.resolve("annotated.vcf.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(gzip))) {
            Files.copy(input, stream);
        }
        Path canonical = run(0, "canonical", gzip);
        assertEquals(List.of("T1", "T2"), column(canonical, "Feature"));
        assertEquals(List.of("1", "2"), column(canonical, "allele_number"));
        assertEquals(List.of("C", "G"), column(canonical, "ALT"));
        assertEquals(List.of("1", "2"), column(canonical, "annotation_index"));
        assertEquals(1 + 7 + 2, Files.readAllLines(canonical.resolve("audit.tsv")).size());
        Path selected = run(0, "mane", gzip);
        assertEquals(List.of(both, mane), column(selected, "raw_CSQ"));
        assertEquals(List.of("2", "3"), column(selected, "annotation_index"));
        assertEquals(List.of("H", "H"), column(selected, "Gene"));
    }

    @Test void geneMapDoesNotPromoteCanonicalWhenManeIsAbsentAtThisVariant() throws IOException {
        Path map = Files.writeString(dir.resolve("map.tsv"), MAP
                + "G\tT1\tGENCODE_CANONICAL\nG\tT2\tMANE_SELECT\nH.1\tT3.1\tGENCODE_CANONICAL\n");
        String target = "C|frameshift_variant|G|Transcript|T2|protein_coding|1";
        String fallback = "C|stop_gained|H.1|Transcript|T3.1|protein_coding|1";
        Path input = vcf(CORE, row(1, "C", C) + row(2, "C", C, target)
                + row(3, "C", fallback, fallback.replace("T3.1", "T3.2"), fallback.replace("H.1", "H.2"))
                + row(4, "C", target.replace("protein_coding", "lncRNA")));
        Path out = run(0, "mane-canonical", input, "--transcripts", map.toString());
        assertEquals(List.of("2", "3"), column(out, "input_row"));
        assertEquals(List.of("2", "1"), column(out, "annotation_index"));
        assertEquals(List.of("T2", "T3.1"), column(out, "Feature"));
        assertEquals(List.of("MANE_SELECT", "GENCODE_CANONICAL"), column(out, "priority"));
        assertEquals(1 + 7, Files.readAllLines(out.resolve("audit.tsv")).size());
    }

    @Test void bravaPrefersFirstManeThenFirstCanonicalWithinEachAlleleAndGene() throws IOException {
        String a = "C|synonymous_variant|G.1|Transcript|TC|protein_coding|1|YES|.";
        String b = "C|missense_variant|G.2|Transcript|TM|protein_coding|1||NM_123.1";
        String c = "G|stop_gained|G.2|Transcript|TG|protein_coding|2|YES|NA";
        String d = "C|stop_gained|H|Transcript|TH|protein_coding|1|YES|";
        Path input = vcf(TAGS, row(1, "C,G", a, b, b.replace("TM", "TM2"), c, d)
                + row(2, "C", a, a.replace("TC", "TC2"), b.replace("protein_coding", "lncRNA")));
        Path out = run(0, "brava", input);
        assertEquals(List.of("TM", "TG", "TH", "TC"), column(out, "Feature"));
        assertEquals(List.of("G.2", "G.2", "H", "G.1"), column(out, "Gene"));
        assertEquals(List.of("1", "2", "1", "1"), column(out, "allele_number"));
        assertEquals(List.of("1", "1", "1", "2"), column(out, "input_row"));
    }

    @Test void worstUsesApi105RanksAndRetainsAllTiesWithinTheRequestedScope() throws IOException {
        String composite = "splice_donor_5th_base_variant&synonymous_variant&stop_gained";
        Path input = vcf(CORE, row(1, "C,G",
                C, "C|" + composite + "|G|Transcript|T2|protein_coding|1",
                "C|stop_gained|G|Transcript|T3|protein_coding|1",
                "C|frameshift_variant|H|Transcript|T4|protein_coding|1",
                "G|missense_variant|G|Transcript|T5|protein_coding|2",
                "C|transcript_ablation|G|Transcript|T6|lncRNA|1"));
        Path allele = run(0, "worst", input, "--group", "allele");
        assertEquals(List.of("T2", "T3", "T5"), column(allele, "Feature"));
        assertEquals(composite, column(allele, "Consequence").get(0));
        String minimum = column(allele, "minimum_terms").get(0);
        assertTrue(minimum.contains("splice_donor_5th_base_variant"));
        assertTrue(minimum.contains("stop_gained"));
        assertFalse(minimum.contains("synonymous_variant"));
        Path gene = run(0, "worst", input, "--group", "allele-gene");
        assertEquals(List.of("T2", "T3", "T4", "T5"), column(gene, "Feature"));
    }

    @Test void rejectsUnrankedTermAndInvalidAlleleAfterValidRecordsWithoutPartialResults() throws IOException {
        for (String invalid : List.of(C.replace("missense_variant", "missense_variant&unknown"),
                C.replace("|1", "|2"), C.replace("|1", "|"))) {
            Path input = vcf(CORE, row(1, "C", C) + row(2, "C", invalid));
            run(2, "worst", input, "--group", "allele");
        }
    }

    @Test void rejectsMissingTagsAmbiguousPolicyAndWrongOptions() throws IOException {
        Path input = vcf(CORE, row(1, "C", C));
        for (String policy : List.of("canonical", "mane", "mane-canonical", "brava", "worst", "unknown"))
            run(2, policy, input);
        run(2, "worst", input, "--group", "gene");
        Path tagged = vcf(CORE + "|CANONICAL", row(1, "C", C + "|YES"));
        run(2, "canonical", tagged, "--group", "allele");
        run(2, "brava", tagged);
        run(2, "brava", vcf(CORE + "|MANE_SELECT", row(1, "C", C + "|NM_001")));
    }

    @Test void rejectsConflictingMapRowsAndInvalidMapSchema() throws IOException {
        Path input = vcf(CORE, row(1, "C", C));
        for (String content : List.of(MAP + "G\tT1\tMANE_SELECT\nG\tT2\tMANE_SELECT\n",
                MAP + "G\tT1\tUNKNOWN\n", "gene\tpriority\ttranscript\nG\tMANE_SELECT\tT1\n")) {
            Path map = Files.writeString(dir.resolve("map.tsv"), content);
            run(2, "mane-canonical", input, "--transcripts", map.toString());
        }
    }

    @Test void missingVcfOrTranscriptMapIsSkipped() throws IOException {
        run(3, "canonical", dir.resolve("missing.vcf"));
        run(3, "mane-canonical", vcf(CORE, row(1, "C", C)),
                "--transcripts", dir.resolve("missing.tsv").toString());
    }
}
