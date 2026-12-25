/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class RStatsLovoTest {
    @TempDir Path temp;
    private static final String HEADER = "sample\tBMI\tage\tsex\n";
    private static final String SAMPLES = HEADER
            + "a\t1\t30\t0\nb\t2\t30\t1\nc\t3\t40\t0\nd\t4\t40\t1\n"
            + "e\t5\t30\t0\nf\t6\t30\t1\ng\t7\t40\t0\nh\t8\t40\t1\n"
            + "i\t9\t30\t0\nj\t10\t30\t1\nk\t11\t40\t0\nl\t12\t40\t1\n";
    private static final String MASKS = "gene\tmask\tvariant\nG\tbroad\tvA\nG\tbroad\tvB\nG\tbroad\tvC\n";
    private static final String CARRIERS = "sample\tvariant\na\tvA\nb\tvA\nc\tvA\nc\tvB\nd\tvB\n";

    private Path run(int expected, String samples, String masks, String carriers, String family,
                     String... extra) throws IOException {
        Path dir = Files.createTempDirectory(temp, "lovo-"), out = dir.resolve("out");
        var args = new ArrayList<>(List.of("r-stats", "lovo", "--response", "BMI", "--family", family,
                "--out", out.toString(), "--no-config", "--no-log"));
        for (String name : List.of("samples", "masks", "carriers")) {
            String data = switch (name) {
                case "samples" -> samples;
                case "masks" -> masks;
                default -> carriers;
            };
            Path file = dir.resolve(name + ".tsv");
            if (data != null) Files.writeString(file, data);
            args.add("--" + name);
            args.add(file.toString());
        }
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    private static List<CSVRecord> read(Path out) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"))) {
            return table.getRecords();
        }
    }

    private static CSVRecord row(List<CSVRecord> rows, String mask, String omitted) {
        var matches = rows.stream().filter(r -> r.get("gene").equals("G") && r.get("mask").equals(mask)
                && r.get("variant_excluded").equals(omitted)).toList();
        assertEquals(1, matches.size(), mask + " " + omitted);
        return matches.get(0);
    }

    private static void check(CSVRecord r, int carriers, int lost, double beta) {
        assertEquals("OK", r.get("status"));
        assertEquals(12, Integer.parseInt(r.get("n")));
        assertEquals(carriers, Integer.parseInt(r.get("carriers")));
        assertEquals(lost, Integer.parseInt(r.get("lost_carriers")));
        assertEquals(beta, Double.parseDouble(r.get("beta")), 1e-8);
    }

    private static void unavailable(CSVRecord r) {
        assertNotEquals("OK", r.get("status"));
        for (String key : List.of("beta", "se", "statistic", "p")) assertEquals("NA", r.get(key), key);
    }

    @Test void droppingOneVariantKeepsPeopleWithAnotherAndDoesNotDropNoncarriers() throws IOException {
        var rows = read(run(0, SAMPLES, MASKS, CARRIERS, "gaussian"));
        assertEquals(4, rows.size());
        var baseline = row(rows, "broad", "ALL");
        // Four distinct carriers with mean 2.5 and eight noncarriers with mean 8.5.
        check(baseline, 4, 0, -6);
        assertEquals(Math.sqrt((5.0 + 42.0) / 10 * (1.0 / 4 + 1.0 / 8)),
                Double.parseDouble(baseline.get("se")), 1e-11);
        assertEquals(-4.519461462928256, Double.parseDouble(baseline.get("statistic")), 1e-10);
        assertEquals(0.0011092680040975, Double.parseDouble(baseline.get("p")), 1e-12);
        check(row(rows, "broad", "vA"), 2, 2, 3.5 - 71.0 / 10);
        check(row(rows, "broad", "vB"), 3, 1, 2.0 - 72.0 / 9);
        var unused = row(rows, "broad", "vC");
        check(unused, 4, 0, -6);
        for (String key : List.of("beta", "se", "statistic", "p"))
            assertEquals(baseline.get(key), unused.get(key), key);
    }

    @Test void maskMembershipIsIndependentEvenForSharedVariants() throws IOException {
        var rows = read(run(0, SAMPLES, MASKS + "G\tnarrow\tvA\n", CARRIERS, "gaussian"));
        assertEquals(6, rows.size());
        check(row(rows, "broad", "ALL"), 4, 0, -6);
        check(row(rows, "narrow", "ALL"), 3, 0, -6);
        var empty = row(rows, "narrow", "vA");
        assertEquals("0", empty.get("carriers"));
        assertEquals("3", empty.get("lost_carriers"));
        unavailable(empty);
    }

    @Test void completeCasesStayFixedAndCarrierCountsExcludeMissingRows() throws IOException {
        String samples = SAMPLES + "m\tNA\t40\t0\nn\t100\tNA\t1\no\t200\t40\tNA\n";
        var rows = read(run(0, samples, MASKS, CARRIERS + "m\tvA\nn\tvB\no\tvC\n", "gaussian",
                "--covariates", "age,sex"));
        // The four age/sex combinations have the same frequencies in each group.
        check(row(rows, "broad", "ALL"), 4, 0, -6);
        check(row(rows, "broad", "vC"), 4, 0, -6);
        for (CSVRecord r : rows) assertEquals("12", r.get("n"));
    }

    @Test void logisticModelReportsLogOddsAndSuppressesSeparatedRefits() throws IOException {
        String samples = "sample\tBMI\na\t1\nb\t1\nc\t1\nd\t0\ne\t0\nf\t1\ng\t1\nh\t1\ni\t0\nj\t0\nk\t0\nl\t0\n";
        String carriers = "sample\tvariant\na\tvA\nb\tvA\nc\tvA\nd\tvB\ne\tvB\n";
        Path out = run(0, samples, MASKS, carriers, "binomial");
        var rows = read(out);
        check(row(rows, "broad", "ALL"), 5, 0, Math.log((3.0 / 2) / (3.0 / 4)));
        check(row(rows, "broad", "vC"), 5, 0, Math.log(2));
        unavailable(row(rows, "broad", "vA"));
        unavailable(row(rows, "broad", "vB"));
        assertTrue(Files.size(out.resolve("WARNINGS.md")) > 0);
    }

    @Test void duplicateOrUnmatchedKeysFailBeforeAnyEstimatesArePublished() throws IOException {
        run(2, SAMPLES + "a\t1\t30\t0\n", MASKS, CARRIERS, "gaussian");
        run(2, SAMPLES, MASKS + "G\tbroad\tvA\n", CARRIERS, "gaussian");
        for (String bad : List.of("c\tvA\n", "unknown\tvA\n", "a\tunknown\n"))
            run(2, SAMPLES, MASKS, CARRIERS + bad, "gaussian");
    }

    @Test void invalidFamilyOrResponseFails() throws IOException {
        run(2, SAMPLES, MASKS, CARRIERS, "poisson");
        run(2, SAMPLES, MASKS, CARRIERS, "binomial");
    }

    @Test void absentInputSkipsWithoutResults() throws IOException {
        run(3, null, MASKS, CARRIERS, "gaussian");
        run(3, SAMPLES, null, CARRIERS, "gaussian");
        run(3, SAMPLES, MASKS, null, "gaussian");
    }

    @Test void exclusionDropsEveryMemberIncludingOverlapsAndRefitsTheVariance() throws IOException {
        var rows=read(run(0,SAMPLES,MASKS,CARRIERS,"gaussian","--omission","exclude"));
        var r=row(rows,"broad","vA");
        assertEquals("9",r.get("n"));
        assertEquals("1",r.get("carriers"));
        assertEquals("3",r.get("lost_carriers"));
        assertEquals("1",r.get("overlapping_carriers"));
        assertEquals("7",r.get("df"));
        assertEquals(-4.5,Double.parseDouble(r.get("beta")),1e-12);
        assertEquals(Math.sqrt(6*1.125),Double.parseDouble(r.get("se")),1e-12);
        assertEquals(1.5,Double.parseDouble(r.get("delta_beta")),1e-12);
        assertEquals("12",row(rows,"broad","vC").get("n"));
    }

    @Test void rebuildsWhenRemovingTheOnlyMembersOfABatch() throws IOException {
        StringBuilder samples=new StringBuilder("sample\tBMI\tcenter\n");
        for (int i=0;i<12;i++) samples.append((char)('a'+i)).append('\t').append(i+1)
                .append(i<3 ? "\tNorth\n" : "\tSouth\n");
        var rows=read(run(0,samples.toString(),MASKS,CARRIERS,"gaussian","--omission","exclude",
                "--batch","center"));
        var r=row(rows,"broad","vA");
        assertEquals("7",r.get("df"));
        assertEquals(-4.5,Double.parseDouble(r.get("beta")),1e-12);
        assertEquals("OK",r.get("status"));
    }

    @Test void ambiguousCarrierInputsAndPolicyFail() throws IOException {
        run(2,SAMPLES,MASKS,CARRIERS,"gaussian","--omission","impute");
        run(2,SAMPLES,MASKS,CARRIERS,"gaussian","--covariates","age,age");
        run(2,SAMPLES,MASKS,CARRIERS,"gaussian","--batch","BMI");
        run(2,SAMPLES,MASKS,CARRIERS.replace("variant\n","variant\tdosage\n"),"gaussian");
        run(2,SAMPLES,MASKS.replace("vC","ALL"),CARRIERS,"gaussian");
    }
}
