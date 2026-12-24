/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VepPickTest {
    @TempDir Path dir;
    private static final String HEADER = "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM"
            + "|CANONICAL|APPRIS|TSL|CCDS|MANE_SELECT|MANE_PLUS_CLINICAL|SOURCE|PICK_LENGTH|Existing_variation";

    private static String transcript(int allele, String gene, String id, String effect) {
        return String.join("|", allele == 1 ? "C" : "G", effect, gene, "Transcript", id, "protein_coding",
                Integer.toString(allele), "", "", "", "", "", "", "Ensembl", "300", "rs10");
    }

    private static String set(String annotation, String field, String value) {
        String[] fields = annotation.split("\\|", -1);
        fields[Arrays.asList(HEADER.split("\\|")).indexOf(field)] = value;
        return String.join("|", fields);
    }

    private static String row(int pos, String alt, String... annotations) {
        return "1\t" + pos + "\t.\tA\t" + alt + "\t.\tPASS\tCSQ=" + String.join(",", annotations) + "\n";
    }

    private Path vcf(int release, String rows) throws IOException {
        String body = "##fileformat=VCFv4.2\n##VEP=\"v" + release + "\"\n"
                + "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: " + HEADER + "\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + rows;
        return Files.writeString(Files.createTempFile(dir, "annotations-", ".vcf"), body);
    }

    private Path run(int expected, int release, Path input, String... options) {
        Path out = dir.resolve("out-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("--select", "pick", "--release", Integer.toString(release),
                "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, VepToolsCli.run(args.toArray(String[]::new), log, log),
                    () -> bytes.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("selected.tsv")));
            assertFalse(Files.exists(out.resolve("audit.tsv")));
        }
        return out;
    }

    private static List<String> column(Path out, String field) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve("selected.tsv"));
        int index = Arrays.asList(lines.get(0).split("\t", -1)).indexOf(field);
        assertTrue(index >= 0, "Missing column " + field);
        return lines.stream().skip(1).map(line -> line.split("\t", -1)[index]).toList();
    }

    @Test void releaseDefaultsMoveManeAheadOfCanonical() throws IOException {
        String canonical = set(transcript(1, "H", "TC", "synonymous_variant"), "CANONICAL", "YES");
        String select = set(transcript(1, "H", "TS", "missense_variant"), "MANE_SELECT", "NM_000001.1");
        String plus = set(transcript(1, "H", "TP", "stop_gained"), "MANE_PLUS_CLINICAL", "NM_000002.1");
        String rows = row(10, "C", plus, canonical, select) + row(11, "C", canonical, plus);
        for (int release : List.of(87, 105, 115)) {
            var out = run(0, release, vcf(release, rows));
            assertEquals(release == 115 ? List.of("TS", "TP") : List.of("TC", "TC"), column(out, "Feature"));
        }
    }

    @Test void release87CanPickANoncodingCanonicalTranscriptOncePerVariant() throws IOException {
        String first = transcript(1, "A", "Coding", "stop_gained");
        String second = set(set(transcript(2, "B", "Other", "intron_variant"),
                "BIOTYPE", "lncRNA"), "CANONICAL", "YES");
        Path in = vcf(87, row(10, "C,G", first, second));
        Path out = run(0, 87, in);
        assertEquals(List.of("Other"), column(out, "Feature"));
        assertEquals(List.of("B"), column(out, "Gene"));
        assertEquals(List.of("2"), column(out, "allele_number"));
        assertEquals(List.of("Coding"), column(run(0, 87, in, "--pick-order", "rank,canonical"), "Feature"));
    }

    @Test void groupsSeparateAltAndGeneAxesAndPreserveNonTranscriptFeaturesInGeneModes() throws IOException {
        String regulatory = String.join("|", "G", "regulatory_region_variant", "", "RegulatoryFeature",
                "Reg", "promoter", "2", "", "", "", "", "", "", "", "", "");
        Path in = vcf(115, row(25, "C,G",
                transcript(1, "H", "T1", "missense_variant"),
                transcript(2, "K", "T2", "stop_gained"),
                transcript(1, "K", "T3", "synonymous_variant"),
                transcript(1, "H", "T4", "intron_variant"),
                regulatory,
                transcript(2, "H", "T6", "frameshift_variant")));
        for (var e : Map.of("variant", List.of("2"), "allele", List.of("1", "2"),
                "gene", List.of("2", "5", "6"), "allele-gene", List.of("1", "2", "3", "5", "6")).entrySet()) {
            var out = run(0, 115, in, "--group", e.getKey(), "--pick-order", "rank");
            assertEquals(e.getValue(), column(out, "annotation_index"), e.getKey());
            assertEquals(7, Files.readAllLines(out.resolve("audit.tsv")).size());
        }
    }

    @Test void customOrderResolvesApprisBeforeTslThenUsesTslForEqualGrades() throws IOException {
        String alternative = set(set(transcript(1, "H", "TA", "stop_gained"), "APPRIS", "A1"), "TSL", "1");
        String principal = set(set(transcript(1, "H", "TP", "intron_variant"), "APPRIS", "P5"), "TSL", "3");
        String supported = set(set(principal, "Feature", "TB"), "TSL", "2");
        Path in = vcf(115, row(2, "C", alternative, principal, supported));
        assertEquals(List.of("TB"), column(run(0, 115, in, "--pick-order", "appris,tsl,rank"), "Feature"));
        assertEquals(List.of("TA"), column(run(0, 115, in, "--pick-order", "tsl,appris,rank"), "Feature"));
    }

    @Test void compoundTermRankingKeepsOnlyTheFirstIncomingTieWithinEachRow() throws IOException {
        String a = transcript(1, "H", "Z", "intron_variant&splice_acceptor_variant");
        String b = transcript(1, "H", "A", "splice_donor_variant");
        String c = transcript(1, "H", "B", "missense_variant");
        Path in = vcf(105, row(1, "C", c, a, b) + row(2, "C", b, a, c));
        Path out = run(0, 105, in, "--pick-order", "rank");
        assertEquals(List.of("Z", "A"), column(out, "Feature"));
        assertEquals(List.of("2", "1"), column(out, "annotation_index"));
    }

    @Test void explicitLengthsAreMatchedByExactFeatureRatherThanMapOrder() throws IOException {
        String a = transcript(1, "H", "T.1", "stop_gained");
        String b = transcript(1, "H", "T.2", "missense_variant");
        Path inline = vcf(115, row(10, "C", a, set(b, "PICK_LENGTH", "630")));
        assertEquals(List.of("T.2"), column(run(0, 115, inline, "--pick-order", "length,rank"), "Feature"));
        String data = Files.readString(vcf(115, row(10, "C", a, b)))
                .replace("|PICK_LENGTH|", "|").replace("|300|", "|");
        Path input = Files.writeString(dir.resolve("without-lengths.vcf"), data);
        Path map = Files.writeString(dir.resolve("lengths.tsv"), "Feature\tPICK_LENGTH\nT.2\t630\nT.1\t300\n");
        var out = run(0, 115, input, "--pick-order", "length,rank", "--lengths", map.toString());
        assertEquals(List.of("T.2"), column(out, "Feature"));
    }

    @Test void rejectsVersionConflictsAndUnsupportedPickingOptions() throws IOException {
        Path input = vcf(87, row(10, "C", transcript(1, "H", "T1", "intron_variant")));
        run(2, 105, input);
        run(2, 87, input, "--group", "transcript");
        run(2, 87, input, "--pick-order", "canonical,unknown");
        run(2, 87, input, "--pick-order", "mane_select,rank");
    }

    @Test void absentVcfSkipsWithARestorationWarning() throws IOException {
        Path out = run(3, 115, dir.resolve("missing.vcf"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
