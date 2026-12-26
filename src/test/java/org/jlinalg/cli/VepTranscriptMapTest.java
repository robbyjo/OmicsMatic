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

class VepTranscriptMapTest {
    @TempDir Path dir;
    private static final String MANE = "MANE_Select";
    private static final String CANON = "Ensembl_canonical";
    private static final String AP = "appris_principal_";
    private static final String MC = "mane-canonical";
    private static final String MAC = "mane-appris-canonical";
    private static final String MCA = "mane-canonical-appris";
    private static final String CONSENSUS = "mane-consensus";
    private static final String HEADER = "gene\ttranscript\tpriority";
    private static final String G = "ENSG00000000001.3";
    private static final String T = "ENST00000000001.7";

    private static String row(String gene, String transcript, String... tags) {
        var fields = new StringBuilder("chr1\tHAVANA\ttranscript\t1\t1000\t.\t+\t.\tgene_id \"")
                .append(gene).append("\"; transcript_id \"").append(transcript)
                .append("\"; gene_type \"protein_coding\"; transcript_type \"protein_coding\"; level 2;");
        for (String tag : tags) fields.append(" tag \"").append(tag).append("\";");
        return fields.append('\n').toString();
    }

    private Path gtf(String content) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "map-", ".gtf"), content);
    }

    private Path invoke(int expected, String... arguments) {
        Path out = dir.resolve("out-" + UUID.randomUUID());
        var argv = new ArrayList<>(Arrays.asList(arguments));
        argv.addAll(List.of("--out", out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, VepToolsCli.run(argv.toArray(String[]::new), log, log),
                    () -> argv + "\n" + bytes.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            for (String file : List.of("targets.tsv", "genes.tsv", "selected.tsv", "audit.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        return out;
    }

    private Path map(int expected, String policy, Path input, String... extra) {
        var args = new ArrayList<>(List.of("transcript-map", "--policy", policy, "--input", input.toString()));
        args.addAll(List.of(extra));
        Path out = invoke(expected, args.toArray(String[]::new));
        if (expected == 0) assertTrue(Files.isRegularFile(out.resolve("genes.tsv")));
        return out;
    }

    private static void assertTargets(Path out, String... expected) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve("targets.tsv"));
        assertEquals(HEADER, lines.get(0));
        assertEquals(Arrays.stream(expected).sorted().toList(), lines.stream().skip(1).sorted().toList());
    }

    @Test void compressedWholeGeneMapIsInvariantToInterleaving() throws IOException {
        String first = row("G", "TC", "basic", CANON, AP + 1);
        String second = row("H", "TH", CANON);
        String third = row("G", "TM", "basic", MANE, "CCDS");
        Path zipped = dir.resolve("all.gtf.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(zipped))) {
            out.write(("##format: gtf\n" + first + second + third).getBytes(StandardCharsets.UTF_8));
        }
        Path reversed = gtf(third + second + first);
        for (String policy : List.of(MC, MAC, MCA, CONSENSUS)) {
            for (Path input : List.of(zipped, reversed)) {
                assertTargets(map(0, policy, input), "G\tTM\tMANE_SELECT", "H\tTH\tGENCODE_CANONICAL");
            }
        }
    }

    @Test void priorityOrdersResolveDisagreementsDifferently() throws IOException {
        Path file = gtf(row("G", "T1", AP + 4) + row("G", "T2", CANON)
                + row("G", "T3", AP + 2) + row("G", "T4", "appris_alternative_1"));
        assertTargets(map(0, MAC, file), "G\tT3\tAPPRIS_PRINCIPAL_2");
        assertTargets(map(0, MCA, file), "G\tT2\tGENCODE_CANONICAL");
        assertTargets(map(0, MC, file), "G\tT2\tGENCODE_CANONICAL");
        Path held = map(0, CONSENSUS, file);
        assertTargets(held);
        assertTrue(Files.readString(held.resolve("genes.tsv")).contains("G"));
        assertFalse(Files.readString(held.resolve("WARNINGS.md")).isBlank());
    }

    @Test void consensusRetainsAgreementAndSolePrincipalEvidence() throws IOException {
        Path file = gtf(row("G", "T", CANON, "basic", AP + 3) + row("H", "U", AP + 5)
                + row("I", "V", "appris_alternative_2", "MANE_Plus_Clinical"));
        assertTargets(map(0, CONSENSUS, file), "G\tT\tAPPRIS_PRINCIPAL_3", "H\tU\tAPPRIS_PRINCIPAL_5");
        assertTargets(map(0, MC, file), "G\tT\tGENCODE_CANONICAL");
        assertTargets(map(0, MCA, file), "G\tT\tGENCODE_CANONICAL", "H\tU\tAPPRIS_PRINCIPAL_5");
    }

    @Test void everyPrincipalGradeIsRecognizedAndLowerNumbersWin() throws IOException {
        var text = new StringBuilder();
        var expected = new ArrayList<String>();
        for (int i = 1; i <= 5; i++) {
            for (int j = 5; j >= i; j--) text.append(row("G" + i, "T" + i + j, AP + j));
            expected.add("G" + i + "\tT" + i + i + "\tAPPRIS_PRINCIPAL_" + i);
        }
        assertTargets(map(0, MAC, gtf(text.toString())), expected.toArray(String[]::new));
    }

    @Test void ambiguousTopTierNeverFallsThroughToAWeakerCandidate() throws IOException {
        String m = row("G", "M1", MANE) + row("G", "M2", MANE) + row("G", "M3", CANON, AP + 1);
        String a = row("H", "A1", AP + 1) + row("H", "A2", AP + 1) + row("H", "A3", AP + 2, CANON);
        String c = row("I", "C1", CANON) + row("I", "C2", CANON) + row("I", "C3", AP + 5);
        Path input = gtf(m + a + c);
        assertTargets(map(0, MAC, input), "I\tC3\tAPPRIS_PRINCIPAL_5");
        assertTargets(map(0, MCA, input), "H\tA3\tGENCODE_CANONICAL");
        assertTargets(map(0, MC, input), "H\tA3\tGENCODE_CANONICAL");
        assertTargets(map(0, CONSENSUS, input));
    }

    @Test void onlyCodingTranscriptsOfCodingGenesAreEligible() throws IOException {
        String exon = row("G", "TC", MANE).replace("\ttranscript\t", "\texon\t");
        String noncoding = row("G", "TX", MANE).replace("transcript_type \"protein_coding\"", "transcript_type \"lncRNA\"");
        String otherGene = row("H", "TH", MANE).replace("gene_type \"protein_coding\"", "gene_type \"lncRNA\"");
        Path input = gtf(exon + noncoding + row("G", "TC", CANON) + otherGene);
        assertTargets(map(0, MAC, input), "G\tTC\tGENCODE_CANONICAL");
    }

    @Test void noMatchingTagWithholdsTheGeneAndWarns() throws IOException {
        Path out = map(0, MC, gtf(row("G", "T", "basic", "MANE_Plus_Clinical", AP + 1)));
        assertTargets(out);
        assertTrue(Files.readAllLines(out.resolve("genes.tsv")).size() > 1);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void stableProjectionIsExplicitAndPreservesParSuffix() throws IOException {
        String suffix = "_PAR_Y";
        Path file = gtf(row(G, T, MANE) + row(G + suffix, T + suffix, CANON).replace("chr1\t", "chrY\t"));
        String exact = G + "\t" + T + "\tMANE_SELECT";
        String par = G + suffix + "\t" + T + suffix + "\tGENCODE_CANONICAL";
        assertTargets(map(0, MC, file), exact, par);
        assertTargets(map(0, MC, file, "--ids", "exact"), exact, par);
        assertTargets(map(0, MC, file, "--ids", "stable"),
                "ENSG00000000001\tENST00000000001\tMANE_SELECT",
                "ENSG00000000001_PAR_Y\tENST00000000001_PAR_Y\tGENCODE_CANONICAL");
    }

    @Test void projectionCannotMergeDifferentGeneOrTranscriptVersions() throws IOException {
        String first = row(G, T, MANE);
        Path genes = gtf(first + row(G.replace(".3", ".4"), "ENST00000000002.1", CANON));
        Path transcripts = gtf(first + row(G, T.replace(".7", ".8"), CANON));
        map(2, MC, genes, "--ids", "stable");
        map(2, MC, transcripts, "--ids", "stable");
    }

    @Test void lateMalformedRecordsCannotLeavePartialMaps() throws IOException {
        String valid = row("G", "T", MANE);
        String other = row("H", "U", CANON);
        for (String invalid : List.of("chr1\tHAVANA\ttranscript\t1\t1000\t.\t+\t.\n",
                other.replace("gene_id \"H\";", ""),
                other.replace("transcript_id \"U\";", ""),
                other.replace("gene_type \"protein_coding\";", ""),
                other.replace("transcript_type \"protein_coding\";", ""))) {
            map(2, MC, gtf(valid + invalid));
        }
    }

    @Test void invalidOptionsAndMismatchingReferenceFail() throws IOException {
        Path input = gtf(row(G, T, MANE));
        map(2, "unknown", input);
        map(2, MC, input, "--ids", "strip");
        map(2, MC, input, "--reference", "gencode-v39");
        map(2, MC, input, "--policy", MAC);
        map(2, MC, input, "--mask", "p194");
    }

    @Test void absentReferenceIsSkippedWithActionableStatus() throws IOException {
        Path out = map(3, MC, dir.resolve("missing.gtf.gz"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
    }

    private Path annotations() throws IOException {
        String canonical = "C|missense_variant|G|Transcript|TC|protein_coding|1";
        String principal = "C|stop_gained|G|Transcript|TP|protein_coding|1";
        String other = "G|synonymous_variant|H|Transcript|TH|protein_coding|2";
        return Files.writeString(dir.resolve("full.vcf"),
                "##fileformat=VCFv4.2\n##VEP=\"v105\"\n"
                + "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: "
                + "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "1\t10\t.\tA\tC\t.\tPASS\tCSQ=" + canonical + "\n"
                + "1\t20\t.\tA\tC,G\t.\tPASS\tCSQ=" + canonical + "," + principal + "," + other + "\n");
    }

    private static List<String> column(Path output, String field) throws IOException {
        List<String> rows = Files.readAllLines(output.resolve("selected.tsv"));
        int index = Arrays.asList(rows.get(0).split("\t", -1)).indexOf(field);
        assertTrue(index >= 0, field);
        return rows.stream().skip(1).map(x -> x.split("\t", -1)[index]).toList();
    }

    @Test void mappedVepSelectionUsesExactGeneWidePriorityAcrossAlleles() throws IOException {
        Path input = gtf(row("G", "TC", CANON) + row("G", "TP", AP + 3) + row("H", "TH", MANE));
        String targets = map(0, MAC, input).resolve("targets.tsv").toString();
        String vcf = annotations().toString();
        Path selected = invoke(0, "--select", "mapped", "--input", vcf, "--transcripts", targets,
                "--mask", "six-term");
        assertEquals(List.of("2", "2"), column(selected, "input_row"));
        assertEquals(List.of("TP", "TH"), column(selected, "Feature"));
        assertEquals(List.of("1", "2"), column(selected, "allele_number"));
        assertEquals(List.of("APPRIS_PRINCIPAL_3", "MANE_SELECT"), column(selected, "priority"));
        assertEquals(List.of("PLOF", "OUTSIDE"), column(selected, "category"));
        assertEquals(5, Files.readAllLines(selected.resolve("audit.tsv")).size());
        invoke(2, "--select", MC, "--input", vcf, "--transcripts", targets);
        invoke(2, "--select", "mapped", "--input", vcf);
    }

    @Test void canonicalMapRemainsCompatibleWithManeCanonicalSelection() throws IOException {
        Path input = gtf(row("G", "TC", CANON) + row("G", "TP", AP + 3) + row("H", "TH", MANE));
        String targets = map(0, MC, input).resolve("targets.tsv").toString();
        Path selected = invoke(0, "--select", MC, "--input", annotations().toString(), "--transcripts", targets);
        assertEquals(List.of("TC", "TC", "TH"), column(selected, "Feature"));
        assertEquals(List.of("GENCODE_CANONICAL", "GENCODE_CANONICAL", "MANE_SELECT"), column(selected, "priority"));
    }
}
