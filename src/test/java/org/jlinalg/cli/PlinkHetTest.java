/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkHetTest {
    @TempDir Path dir;
    private Path prefix;
    private static final String FAM = "F A 0 0 1 -9\nF B 0 0 2 -9\nF C A B 2 -9\n"
            + "G A 0 0 1 -9\nH Z 0 0 0 -9\n";
    private static final String BIM = "1 rsA 0 10 A G\n1 rsB 0 20 G T\n22 mono 0 30 C T\n";

    @BeforeEach void family() throws IOException {
        prefix = dir.resolve("family");
        Files.writeString(Path.of(prefix + ".fam"), FAM);
        Files.writeString(Path.of(prefix + ".bim"), BIM);
        // A1 counts in FAM order: rsA 2,1,2,NA,NA; rsB 1,0,NA,2,NA. All five
        // have a call at the monomorphic marker. It must not rescue H/Z.
        bed(0x48, 1, 0x1e, 1, 0, 0);
    }

    private void bed(int... packed) throws IOException {
        var data = new ByteArrayOutputStream();
        data.write(0x6c);
        data.write(0x1b);
        data.write(1);
        for (int b : packed) data.write(b);
        Files.write(Path.of(prefix + ".bed"), data.toByteArray());
    }

    private Path run(int expected, String... extra) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "het", "--bfile", prefix.toString(),
                "--out", out.toString(), "--no-config", "--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            assertFalse(Files.exists(out.resolve("het.tsv")));
            if (expected == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private static Map<String,Map<String,String>> rows(Path out) throws IOException {
        var result = new LinkedHashMap<String,Map<String,String>>();
        try (var table = PhmTables.open(out.resolve("het.tsv"))) {
            assertEquals(List.of("FID", "IID", "O(HOM)", "E(HOM)", "N(NM)", "F", "HET_RATE", "STATUS"),
                    table.getHeaderNames());
            for (var r : table) {
                assertTrue(r.isConsistent());
                assertNull(result.put(r.get("FID") + "/" + r.get("IID"), r.toMap()));
            }
        }
        return result;
    }

    private static void check(Map<String,String> row, int hom, double expected,
                              int called, double f, double rate) {
        assertNotNull(row);
        assertEquals("OK", row.get("STATUS"));
        assertEquals(hom, Integer.parseInt(row.get("O(HOM)")));
        assertEquals(expected, Double.parseDouble(row.get("E(HOM)")), 1e-12);
        assertEquals(called, Integer.parseInt(row.get("N(NM)")));
        assertEquals(f, Double.parseDouble(row.get("F")), 1e-12);
        assertEquals(rate, Double.parseDouble(row.get("HET_RATE")), 1e-12);
    }

    @Test void founderFrequenciesAndSampleSpecificMissingCalls() throws Exception {
        Path out = run(0);
        var r = rows(out);
        assertEquals(List.of("F/A","F/B","F/C","G/A","H/Z"), List.copyOf(r.keySet()));
        // Founder allele frequencies are 3/4 at rsA and 3/6 at rsB.
        check(r.get("F/A"), 1, 9.0/8, 2, -1.0/7, 0.5);
        check(r.get("F/B"), 1, 9.0/8, 2, -1.0/7, 0.5);
        check(r.get("F/C"), 1, 5.0/8, 1, 1, 0);
        check(r.get("G/A"), 1, 0.5, 1, 1, 0);
        var empty = r.get("H/Z");
        assertEquals("NO_CALLS", empty.get("STATUS"));
        assertEquals("0", empty.get("O(HOM)"));
        assertEquals(0, Double.parseDouble(empty.get("E(HOM)")), 0);
        assertEquals("0", empty.get("N(NM)"));
        assertEquals("NA", empty.get("F"));
        assertEquals("NA", empty.get("HET_RATE"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertEquals(r, rows(run(0, "--small-sample", "false", "--nonfounders", "false")));
    }

    @Test void correctionUsesCalledFounderChromosomesAtEachMarker() throws Exception {
        var r = rows(run(0, "--small-sample", "true"));
        // At rsA multiply expected heterozygosity by 4/3, at rsB by 6/5.
        check(r.get("F/A"), 1, 0.9, 2, 1.0/11, 0.5);
        check(r.get("F/B"), 1, 0.9, 2, 1.0/11, 0.5);
        check(r.get("F/C"), 1, 0.5, 1, 1, 0);
        check(r.get("G/A"), 1, 0.4, 1, 1, 0);
    }

    @Test void nonfounderOptionChangesOnlyMarkersWithAdditionalReferenceCalls() throws Exception {
        var r = rows(run(0, "--nonfounders", "true"));
        // F/C adds two copies at rsA, giving frequency 5/6. F/C is missing at rsB.
        check(r.get("F/A"), 1, 11.0/9, 2, -2.0/7, 0.5);
        check(r.get("F/C"), 1, 13.0/18, 1, 1, 0);
        check(r.get("G/A"), 1, 0.5, 1, 1, 0);
    }

    @Test void markerVariableOnlyInChildDependsOnReferencePopulation() throws Exception {
        bed(0x48, 1, 0x1e, 1, 0x20, 0);
        check(rows(run(0)).get("F/C"), 1, 5.0/8, 1, 1, 0);
        // One heterozygote among five samples at the extra marker.
        check(rows(run(0, "--nonfounders", "true")).get("F/C"), 1,
                13.0/18 + 0.82, 2, -122.0/103, 0.5);
    }

    @Test void keepUsesBothIdsBeforeFrequencyEstimationAndRetainsFamOrder() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "G A\nF B\n");
        var r = rows(run(0, "--keep", keep.toString()));
        assertEquals(List.of("F/B","G/A"), List.copyOf(r.keySet()));
        check(r.get("F/B"), 1, 1, 2, 0, 0.5);
        check(r.get("G/A"), 1, 0.5, 1, 1, 0);
    }

    @Test void sdReviewLeavesTheUnderlyingCoefficientsUnchanged() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "F A\nF B\nF C\nG A\n");
        var base = rows(run(0, "--keep", keep.toString()));
        for (String sd : List.of("sample", "population"))
            assertEquals(base, rows(run(0, "--keep", keep.toString(), "--sd", sd, "--cutoff", "3")));
    }

    @Test void noInformativeVariantsOrRetainedSamplesSkips() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "F Z\n");
        run(3, "--keep", keep.toString());
        bed(0, 0, 0, 0, 0, 0);
        run(3);
        run(3, "--small-sample", "true");
    }

    @Test void missingBfileOrKeepSkips() throws Exception {
        run(3, "--keep", dir.resolve("absent").toString());
        prefix = dir.resolve("absent");
        run(3);
    }

    @Test void duplicateKeepOrSampleIsInvalid() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "G A\nG A\n");
        run(2, "--keep", keep.toString());
        Files.writeString(Path.of(prefix + ".fam"), FAM.replace("G A", "F A"));
        run(2);
    }

    @Test void rejectNonAutosomalAndMalformedRowsEvenAfterValidMarkers() throws Exception {
        Path bim = Path.of(prefix + ".bim");
        for (String invalid : List.of("X rsB 0 20 G T", "23 rsB 0 20 G T", "1 rsB 0 20 G",
                                      "1 rsB 0 bad G T")) {
            Files.writeString(bim, BIM.replace("1 rsB 0 20 G T", invalid));
            run(2);
        }
    }

    @Test void rejectTruncatedBedAndNonzeroUnusedBits() throws Exception {
        bed(0x48, 1, 0x1e, 1, 0);
        run(2);
        bed(0x48, 1, 0x1e, 5, 0, 0);
        run(2);
    }

    @Test void rejectIncompleteOrMalformedSettings() throws Exception {
        run(2, "--sd", "sample");
        run(2, "--cutoff", "3");
        run(2, "--sd", "unknown", "--cutoff", "3");
        for (String invalid : List.of("-1", "NaN", "Infinity", "x"))
            run(2, "--sd", "population", "--cutoff", invalid);
        run(2, "--small-sample", "sometimes");
        run(2, "--nonfounders", "sometimes");
    }
}
