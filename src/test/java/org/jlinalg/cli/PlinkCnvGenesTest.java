/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkCnvGenesTest {
    @TempDir Path dir;
    private int attempt;
    private static final String HEADER = "FID IID CHR BP1 BP2 TYPE SCORE SITES\n";
    private static final String FAM = "A I 0 0 1 1\nB I 0 0 2 2\n";
    private static final String CALL = "A I 1 100 199 1 11 8\n";
    private static final String REGION = "1 199 200 G\n";

    private Path run(int expected, String fam, String calls, String regions, String... options)
            throws IOException {
        Path out = dir.resolve("result-" + ++attempt);
        Path data = dir.resolve("panel-" + attempt + ".cnv");
        if (calls != null) Files.writeString(data, HEADER + calls);
        var args = new ArrayList<>(List.of("--task", "cnv-genes", "--out", out.toString(),
                "--cnv", data.toString(), "--fam", Files.writeString(dir.resolve("panel.fam"), fam).toString(),
                "--regions", Files.writeString(dir.resolve("genes.txt"), regions).toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int status = PlinkToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, () -> args + "\n" + bytes.toString(UTF_8));
        }
        if (expected != 0) {
            String log = bytes.toString(UTF_8);
            assertTrue(log.contains(expected == 3 ? "SKIP3" : "FAIL2"), log);
            for (String name : List.of("events.tsv", "regions.tsv", "map.tsv", "summary.csv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static Map<String, Integer> frequencies(Path out) throws IOException {
        Map<String, Integer> result = new HashMap<>();
        try (var events = PhmTables.open(out.resolve("events.tsv"),
                "region", "row", "FID", "IID", "CHR", "BP1", "BP2", "TYPE", "SCORE", "SITES", "FREQ")) {
            for (var row : events) {
                assertTrue(row.isConsistent());
                String key = row.get("region") + "/" + row.get("row");
                assertNull(result.put(key, Integer.valueOf(row.get("FREQ"))), key);
            }
        }
        return result;
    }

    private static void summary(Path out, String... expected) throws IOException {
        var lines = Files.readAllLines(out.resolve("summary.csv"));
        assertEquals("File Name,CopyN,Case,Control", lines.get(0));
        assertEquals(List.of(expected).stream().sorted().toList(), lines.stream().skip(1).sorted().toList());
    }

    @Test void reportedCopyNumbersCountCallsWhileCarrierTotalsUseBothFamilyIds() throws IOException {
        // The case and control share an IID. The first two rows are identical calls.
        String calls = CALL + CALL + "B I 1 100 299 0 34 9\nA I 1 100 199 2 2 1\n"
                + "B I 1 200 300 4 8 23\nB I 1 198 199 3 2 8\n";
        Path out = run(0, FAM, calls, REGION + "2 99 200 EMPTY\n");
        summary(out, "G.log,0,1,0", "G.log,del,0,2", "G.log,2,0,1", "G.log,dup,1,0", "G.log,4,1,0");
        assertEquals(Map.of("G/2", 4, "G/3", 4, "G/4", 4, "G/5", 4, "G/6", 1, "G/7", 1),
                frequencies(out));
        var totals = Files.readAllLines(out.resolve("regions.tsv"));
        assertEquals("region\tevents\tcarriers\tcases\tcontrols", totals.get(0));
        assertEquals(List.of("EMPTY\t0\t0\t0\t0", "G\t6\t2\t1\t1"),
                totals.stream().skip(1).sorted().toList());
    }

    @Test void regionMembershipIncludesEndpointsAndFrequencyUsesTheEntireSelectedInterval()
            throws IOException {
        // The 100-base call covers exactly half the 200-base call. G touches the last base
        // of the shorter call. H starts one base later and sees only the longer call.
        String calls = CALL + "B I 1 100 299 3 2 1\nA I 2 100 299 1 4 7\n";
        Path out = run(0, FAM, calls, REGION + "1 200 300 H\n");
        assertEquals(Map.of("G/2", 2, "G/3", 2, "H/3", 1), frequencies(out));
        summary(out, "G.log,del,0,1", "G.log,dup,1,0", "H.log,dup,1,0");
        Map<String, List<Integer>> map = new HashMap<>();
        try (var table = PhmTables.open(out.resolve("map.tsv"), "region", "CHR", "SNP", "CM", "BP")) {
            for (var r : table) {
                assertEquals("1", r.get("CHR"));
                assertEquals("p1-" + r.get("BP"), r.get("SNP"));
                assertEquals(0.0, Double.parseDouble(r.get("CM")));
                map.computeIfAbsent(r.get("region"), k -> new ArrayList<>()).add(Integer.valueOf(r.get("BP")));
            }
        }
        assertEquals(Map.of("G", List.of(100, 199, 200, 299, 300), "H", List.of(100, 299, 300)), map);
    }

    @Test void methodTwoOverlapIncludesTheHistoricalTolerance() throws IOException {
        // Ratios against the full interval are 0.4999995 (accepted) and 0.4999985 (rejected).
        String calls = "A I 1 1 2000000 1 2 10\nB I 1 1 999999 1 2 10\nA I 1 1 999997 1 2 10\n";
        assertEquals(Map.of("G/2", 2, "G/3", 3, "G/4", 2), frequencies(run(0, FAM, calls, REGION)));
    }

    @Test void typeSiteAndWidthFiltersApplyBeforeFrequency() throws IOException {
        String calls = CALL + "B I 1 100 199 0 3 8\nA I 1 100 199 2 2 8\n"
                + "B I 1 100 199 3 7 8\nB I 1 100 199 4 2 8\n"
                + "A I 1 100 198 1 4 8\nB I 1 100 199 1 5 7\n";
        String region = "1 100 101 G\n";
        // PLINK width is stop minus start. Here a 100-base inclusive call has width 0.099 kb.
        Path del = run(0, FAM, calls, region, "--cnv-type", "del",
                "--cnv-kb", "0.099", "--cnv-sites", "8");
        assertEquals(Map.of("G/2", 2, "G/3", 2), frequencies(del));
        summary(del, "G.log,del,0,1", "G.log,0,1,0");
        Path dup = run(0, FAM, calls, region, "--cnv-type", "dup");
        assertEquals(Map.of("G/5", 2, "G/6", 2), frequencies(dup));
        summary(dup, "G.log,dup,1,0", "G.log,4,1,0");
    }

    @Test void missingStatusUnknownSexAndUnmatchedPeopleContributeNoEvents() throws IOException {
        String fam = FAM + "C I 0 0 1 0\nD I 0 0 2 -9\nE I 0 0 0 2\n";
        StringBuilder calls = new StringBuilder(CALL);
        for (String fid : List.of("C", "D", "E", "absent"))
            calls.append(fid).append(" I 1 100 199 1 11 8\n");
        Path out = run(0, fam, calls.toString(), REGION);
        assertEquals(Map.of("G/2", 1), frequencies(out));
        summary(out, "G.log,del,0,1");
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void rejectsAmbiguousJoinsAndInvalidRangesWithoutPublishingPartialResults() throws IOException {
        run(2, FAM + "A I 0 0 1 2\n", CALL, REGION);
        run(2, FAM + "F_A B 0 0 1 1\nF A_B 0 0 2 2\n", CALL, REGION);
        run(2, FAM, CALL, REGION + "2 100 200 G\n");
        run(2, FAM, CALL, "1 0 100 G\n");
        run(2, FAM, CALL + "B I 1 200 199 3 2 4\n", REGION);
        run(2, FAM, CALL + "B I 1 100 199 3 2\n", REGION);
        run(2, FAM, CALL, REGION, "--cnv-type", "invalid");
    }

    @Test void skipsIfAFileOrEligiblePopulationIsMissing() throws IOException {
        run(3, FAM, null, REGION);
        run(3, "A I 0 0 0 2\nB I 0 0 1 -9\n", CALL, REGION);
    }
}
