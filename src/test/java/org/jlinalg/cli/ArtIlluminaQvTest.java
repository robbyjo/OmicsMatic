/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import java.util.Locale;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ArtIlluminaQvTest {
    private static final String FULL = "sample\tlocus\tgenotype\tquality\ttotal_reads\tunexpl_reads"
            + "\tweight_dist\twarnings\tquery_type\tedit\tsize\tdiv\tqv";
    private static final String LOO = FULL + "\tavail_edit\tavail_size\tavail_div\tavail_qv";
    private static final String SUMMARY = "panel\tsamples\tloci\trows\tgenotype_rows\toutside_cmrg_haplotypes"
            + "\tcmrg_loci\tunavailable_haplotypes\thaplotypes\tinfinite_qv\tmean_qv\tmedian_qv"
            + "\tlt17\tfrom17_lt23\tfrom23_lt33\tfrom33_lt43\tge43\tge33"
            + "\tfrac_lt17\tfrac_from17_lt23\tfrac_from23_lt33\tfrac_from33_lt43\tfrac_ge43\tfrac_ge33";
    private static final String NA = "NA\tNA\tNA\tNA";
    private static final String EXACT = "0\t500\t0.000000000\tinf";
    private static final String TEN = "50\t500\t0.100000000\t10.000000000";
    private static final String LOW = "100\t1000\t0.100000000\t10.000000000";
    private static final String META = "S\tAGRN\tCHM13,HG00438.2\t3.2\t100\t4\t0.01000\t*\t";

    @TempDir Path folder;
    private final List<String> warnings = new ArrayList<>();

    private static String block(String locus, String first, String second, String gt) {
        String meta = META.replace("AGRN", locus);
        return meta + "hap\t" + first + "\n" + meta + "hap\t" + second + "\n" + meta + "gt\t" + gt + "\n";
    }

    private static String alignment(int edit, int size) {
        double div = (double) edit / size;
        return String.format(Locale.ROOT, "%d\t%d\t%.9f\t%.9f", edit, size, div, -10 * Math.log10(div));
    }

    private static String fixture() {
        return FULL + "\n" + block("AGRN", TEN, TEN, LOW);
    }

    private Path table(String text) throws IOException {
        return Files.writeString(folder.resolve("benchmark.csv"), text);
    }

    private Path gzip(String text) throws IOException {
        Path file = folder.resolve("benchmark.csv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private String[] summary() throws IOException {
        List<String> data = Files.readAllLines(folder.resolve("summary.tsv"));
        assertEquals(2, data.size());
        assertEquals(SUMMARY, data.get(0));
        String[] row = data.get(1).split("\t", -1);
        assertEquals(24, row.length);
        return row;
    }

    private void invalid(String text) throws IOException {
        Path input = table(text);
        assertThrows(IOException.class, () -> ArtIlluminaQv.summarize(input, folder, warnings));
        assertFalse(Files.exists(folder.resolve("summary.tsv")));
    }

    @Test void cmrgMembershipMatchesTheSortedSupplementaryTableIdentifiers() throws Exception {
        assertEquals(256, ArtIlluminaQv.CMRG.size());
        String sorted = String.join("\n", ArtIlluminaQv.CMRG.stream().sorted().toList()) + "\n";
        String sha = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
                .digest(sorted.getBytes(StandardCharsets.US_ASCII)));
        assertEquals("164758c219827c19a3143b5d5fb671070fcdb57e66cf82649e6d67dd9691e7ec", sha);
    }

    @Test void originalQvDefinesBinsButBoundedQvDefinesTheMedian() throws IOException {
        // Raw inf with size 500 becomes 40 for location summaries only.
        String data = "# publication metadata\n" + FULL + "\n"
                + block("MUC5B", EXACT, NA, NA)
                + block("MUC1", TEN, TEN, LOW)
                + block("MUC4", EXACT, EXACT, "0\t1000\t0\tinf");
        assertTrue(ArtIlluminaQv.summarize(gzip(data.replace("\n", "\r\n")), folder, warnings));
        String[] row = summary();
        assertEquals("full\t1\t3\t9\t3\t2\t2\t1\t3\t1\t20.0\t10.0\t2\t0\t0\t0\t1\t1",
                String.join("\t", Arrays.copyOf(row, 18)));
        assertEquals(2.0 / 3, Double.parseDouble(row[18]));
        assertEquals(1.0 / 3, Double.parseDouble(row[22]));
        assertEquals(1.0 / 3, Double.parseDouble(row[23]));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("UNAVAILABLE")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("INFINITE QV")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("PARTIAL TABLE")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("CMRG SELECTION")));
    }

    @Test void infiniteQvAboveFloorUsesSizeOfEachHaplotypeSeparately() throws IOException {
        String data = FULL + "\n" + block("ABO", "0\t50000\t0\tInf", "0\t500000\t0\tinf", "0\t550000\t0\tinf");
        assertTrue(ArtIlluminaQv.summarize(table(data), folder, warnings));
        String[] row = summary();
        assertEquals(55, Double.parseDouble(row[10]), 1e-13);
        assertEquals(55, Double.parseDouble(row[11]), 1e-13);
        assertEquals("2", row[16]);
    }

    @Test void looUsesPredictedQvEvenWhenTheAvailableHaplotypeIsExact() throws IOException {
        String data = LOO + "\n" + block("AGRN", TEN + "\t" + EXACT, TEN + "\t" + EXACT,
                LOW + "\t0\t1000\t0\tinf");
        // The revised plotting script does not remove uncertain but scored calls.
        data = data.replace("\t0.01000\t*\t", "\t123.45678\tAmbiguous\t");
        assertTrue(ArtIlluminaQv.summarize(table(data), folder, warnings));
        assertEquals("loo\t1\t1\t3\t1\t0\t1\t0\t2\t0\t10.0\t10.0\t2\t0\t0\t0\t0\t0"
                + "\t1.0\t0.0\t0.0\t0.0\t0.0\t0.0", String.join("\t", summary()));
    }

    @Test void intervalBoundariesAreLeftInclusiveOnThePublishedNineDigitValues() throws IOException {
        String data = FULL + "\n"
                + block("ABO", alignment(9619,482092), alignment(2497,498217), alignment(12116,980309))
                + block("BRAF", alignment(2497,4982170), alignment(743,14824799), alignment(3240,19806969));
        assertTrue(ArtIlluminaQv.summarize(table(data), folder, warnings));
        String[] row = summary();
        assertEquals(28.0, Double.parseDouble(row[11]));
        assertEquals("0\t1\t1\t1\t1\t2\t0.0\t0.25\t0.25\t0.25\t0.25\t0.5",
                String.join("\t", Arrays.copyOfRange(row, 12, 24)));
    }

    @ParameterizedTest
    @ValueSource(strings = {"AGRN","HLA-A"})
    void emptyDenominatorProducesExplicitCountsWithoutFalseFractions(String locus) throws IOException {
        String data = FULL + "\n" + (locus.equals("AGRN") ? block(locus, NA, NA, NA) : block(locus, TEN, TEN, LOW));
        assertFalse(ArtIlluminaQv.summarize(table(data), folder, warnings));
        String[] row = summary();
        assertEquals(locus.equals("AGRN") ? "2" : "0", row[7]);
        assertEquals("0", row[8]);
        for (int i : new int[]{10, 11, 18, 19, 20, 21, 22, 23}) assertEquals("NA", row[i]);
        assertTrue(warnings.stream().anyMatch(x -> x.contains("NO_RESULT")));
    }

    @Test void headerOnlyHasNoResult() throws IOException {
        assertFalse(ArtIlluminaQv.summarize(table(FULL + "\n"), folder, warnings));
        assertEquals("0", summary()[3]);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "# comment\n", "sample\tlocus\n", "sample,locus\n", FULL+"\n\n",
            FULL + "\n" + META + "hap\t" + EXACT + "\n", LOO + "\n" + META + "hap\t" + EXACT + "\n"})
    void invalidHeaderOrIncompleteBlockFails(String text) throws IOException {
        invalid(text);
    }

    @ParameterizedTest
    @ValueSource(strings = {"0\t500\t0\t0", "1\t500\t0.002\tInf", "50\t500\t0.15\t10",
            "50\t500\t0.1\t10.1", "500\t100\t5\t1", "0\t0\t0\tinf", "1\t-1\t0\tinf",
            "0\t500\t0\tNaN", "NA\tNA\tNA\t0", "1\t500\t0.002\tNA", "1\t2\t0.5\t-Inf",
            "2147483648\t2147483648\t1\t0", "50\t500\t0.1\t10\t", "50\t500\t0.1\t1e1"})
    void badHaplotypeFieldsFailEvenOutsideTheSelectedPanel(String bad) throws IOException {
        invalid(fixture() + block("HLA-A", bad, TEN, LOW));
    }

    @ParameterizedTest
    @ValueSource(strings = {"\tAGRN\tA,B\t3\t100\t4\t0\t*", "S\t\tA,B\t3\t100\t4\t0\t*",
            "S\tAGRN\tA\t3\t100\t4\t0\t*", "S\tAGRN\tA,\t3\t100\t4\t0\t*",
            "S\tAGRN\tA,B\tNaN\t100\t4\t0\t*", "S\tAGRN\tA,B\t3\t100\t101\t0\t*",
            "S\tAGRN\tA,B\t3\t100\t4\t-3\t*", "S\tAGRN\tA,B\t3\t100\t4\t0\t"})
    void malformedCallMetadataFails(String metadata) throws IOException {
        invalid(fixture().replace(META, metadata + "\t"));
    }

    @Test void noPartialOutputOnDuplicateKeyOrLateDamage() throws IOException {
        invalid(fixture() + block("AGRN", TEN, TEN, LOW));
        invalid(fixture() + block("ABO", TEN, TEN, LOW).replaceFirst("ABO", "BRAF"));
        invalid(fixture() + block("ABO", TEN, TEN, LOW).replaceFirst("hap", "gt"));
    }

    @Test void inconsistentGenotypeFailsEvenThoughItDoesNotEnterTheMedian() throws IOException {
        invalid(FULL + "\n" + block("AGRN", EXACT, TEN, LOW));
        invalid(FULL + "\n" + block("AGRN", NA, TEN, LOW));
        invalid(FULL + "\n" + block("AGRN", TEN, TEN, NA));
    }

    @Test void looFieldsMustBeValidAndDoNotAdmitTheSamplesOwnHaplotype() throws IOException {
        String data = LOO + "\n" + block("AGRN", TEN + "\t" + EXACT, TEN + "\t" + EXACT,
                LOW + "\t0\t1000\t0\tinf");
        invalid(data.replace("CHM13", "S.1"));
        invalid(data.replace(EXACT, NA));
        invalid(data.replace("1000\t0\tinf", "999\t0\tinf"));
    }

    @Test void truncatedGzipFailsBeforePublishing() throws IOException {
        Path path = gzip(fixture());
        byte[] bytes = Files.readAllBytes(path);
        Files.write(path, Arrays.copyOf(bytes, bytes.length - 4));
        assertThrows(IOException.class, () -> ArtIlluminaQv.summarize(path, folder, warnings));
        assertFalse(Files.exists(folder.resolve("summary.tsv")));
    }

    @Test void preserveExistingReport() throws IOException {
        Path report = Files.writeString(folder.resolve("summary.tsv"), "prior");
        Path path = table(fixture());
        assertThrows(FileAlreadyExistsException.class, () -> ArtIlluminaQv.summarize(path, folder, warnings));
        assertEquals("prior", Files.readString(report));
    }
}
