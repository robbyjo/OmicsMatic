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

final class PlinkGenomeTest {
    @TempDir Path dir;
    private Path prefix, keep;

    @BeforeEach void panel() throws IOException {
        prefix = dir.resolve("panel");
        Files.writeString(Path.of(prefix + ".fam"), "F A 0 0 1 -9\nF B 0 0 2 -9\n0 A 0 0 1 -9\n"
                + "0 D 0 0 2 -9\nH Z 0 0 1 -9\nH M 0 0 2 -9\n");
        // Raw BED codes by sample. 0/A duplicates F/A, H/Z is homozygous and H/M has no calls.
        // F/B and F/A disagree on which of the last two sites is missing.
        String[] calls = {"2200012", "2222021", "2200012", "2033331", "0000000", "1111111"};
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (int v = 0; v < calls[0].length(); v++) {
            bim.append("1 rs").append(v).append(" 0 ").append(10 + v).append(" A G\n");
            for (int start = 0; start < calls.length; start += 4) {
                int packed = 0;
                for (int i = start; i < Math.min(start + 4, calls.length); i++)
                    packed |= (calls[i].charAt(v) - '0') << (2 * (i - start));
                bed.write(packed);
            }
        }
        Files.writeString(Path.of(prefix + ".bim"), bim);
        Files.write(Path.of(prefix + ".bed"), bed.toByteArray());
        keep = Files.writeString(dir.resolve("samples"), "0 D\n0 A\nF B\nF A\n");
    }

    private Path run(int expected, String cutoff, String boundary, String... extra) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "genome", "--bfile", prefix.toString(),
                "--out", out.toString(), "--no-config", "--no-log"));
        if (cutoff != null) args.addAll(List.of("--cutoff", cutoff));
        if (boundary != null) args.addAll(List.of("--boundary", boundary));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            for (String name : List.of("pairs.tsv", "expectations.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
            if (expected == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private static Map<String,Map<String,String>> rows(Path out) throws IOException {
        var result = new LinkedHashMap<String,Map<String,String>>();
        try (var table = PhmTables.open(out.resolve("pairs.tsv"))) {
            assertEquals(19, table.getHeaderNames().size());
            for (var row : table) {
                assertTrue(row.isConsistent());
                String id = row.get("FID1") + "/" + row.get("IID1") + " "
                        + row.get("FID2") + "/" + row.get("IID2");
                assertNull(result.put(id, row.toMap()), id);
            }
        }
        return result;
    }

    @Test void fourChromosomesWithTwoCopiesEach() throws Exception {
        var fit = new PlinkGenomeIbd();
        fit.add(4, 2);
        fit.add(2, 1);
        fit.add(10, 10);
        var e = fit.mean();
        assertEquals(1, fit.informative);
        assertEquals(1, fit.fixed);
        assertEquals(1, fit.tooFew);
        assertArrayEquals(new double[]{1.0 / 3, 0, 2.0 / 3, 2.0 / 3, 1.0 / 3},
                new double[]{e.e00(), e.e01(), e.e02(), e.e11(), e.e12()}, 1e-14);
        var raw = e.estimate(10, 4, 4, PlinkGenomeIbd.Mode.UNBOUNDED);
        assertEquals(1.2, raw.z0(), 1e-14);
        assertEquals(-0.5, raw.pi(), 1e-14);
        assertEquals(0, e.estimate(10, 4, 4, PlinkGenomeIbd.Mode.BOUNDED).pi());
        assertNull(e.estimate(0, 0, 0, PlinkGenomeIbd.Mode.BOUNDED));
    }

    @Test void nudgePreservesTheEstimatedFraction() {
        var m = new PlinkGenomeIbd.Moments(.25, .5, .25, .5, .5);
        var b = m.estimate(8, 1, 2, PlinkGenomeIbd.Mode.BOUNDED);
        var a = m.estimate(8, 1, 2, PlinkGenomeIbd.Mode.NUDGE);
        assertEquals(.5, b.pi());
        assertEquals(.5, b.z2());
        assertEquals(b.pi(), a.pi());
        assertEquals(.25, a.z0());
        assertEquals(.5, a.z1());
        assertEquals(.25, a.z2());
    }

    @Test void countsMissingCallsAndDuplicates() throws Exception {
        var r = rows(run(0, "1", "ge"));
        assertEquals(15, r.size());
        var pair = r.get("F/A F/B");
        assertEquals("5", pair.get("N"));
        assertEquals("0", pair.get("IBS0"));
        assertEquals("2", pair.get("IBS1"));
        assertEquals("3", pair.get("IBS2"));
        assertEquals("0.8", pair.get("DST"));
        assertEquals("1", pair.get("HETHET"));
        assertEquals("NA", pair.get("RATIO"));
        var duplicate = r.get("F/A 0/A");
        assertEquals("1.0", duplicate.get("PI_HAT"));
        assertEquals("yes", duplicate.get("FLAG"));
        var absent = r.get("F/A H/M");
        assertEquals("UNRESOLVED", absent.get("STATUS"));
        for (String col : List.of("Z0","Z1","Z2","PI_HAT","DST","PPC","RATIO","FLAG"))
            assertEquals("NA", absent.get(col));
    }

    @Test void explicitStrictBoundaryRetainsUnresolved() throws Exception {
        var r = rows(run(0, "1", "gt", "--report", "flagged"));
        assertEquals(5, r.size());
        assertTrue(r.values().stream().allMatch(v -> "UNRESOLVED".equals(v.get("STATUS"))));
        var limited = rows(run(0, "1", "ge", "--report", "flagged", "--keep", keep.toString()));
        assertEquals("yes", limited.get("F/A 0/A").get("FLAG"));
        assertEquals(1, limited.size());
        assertEquals(limited, rows(run(0, "1", "ge", "--min", "1", "--keep", keep.toString())));
    }

    @Test void partitionedOutputEqualsWholeScan() throws Exception {
        var expected = Files.readAllLines(run(0, null, null).resolve("pairs.tsv"));
        var actual = new ArrayList<String>();
        for (int i = 1; i <= 4; i++) {
            var p = run(0, null, null, "--part", Integer.toString(i), "--parts", "4");
            var lines = Files.readAllLines(p.resolve("pairs.tsv"));
            actual.addAll(lines.subList(i == 1 ? 0 : 1, lines.size()));
        }
        assertEquals(expected, actual);
    }

    @Test void ppcSkipsEqualGapAndResetsOnChromosomeChange() throws Exception {
        Path bim = Path.of(prefix + ".bim");
        Files.writeString(bim, Files.readString(bim).replace("1 rs6", "2 rs6"));
        var r = rows(run(0, null, null, "--ppc-gap", "1"));
        assertEquals("2", r.get("F/A 0/A").get("HETHET"));
        assertEquals("3", rows(run(0, null, null, "--ppc-gap", "0")).get("F/A 0/A").get("HETHET"));
    }

    @Test void thresholdComparesUnroundedEstimate() throws Exception {
        var gt = PlinkGenome.Options.parse(Map.of("cutoff", "0.125", "boundary", "gt"));
        assertFalse(gt.flag(.125));
        assertFalse(gt.flag(Math.nextDown(.125)));
        assertTrue(gt.flag(Math.nextUp(.125)));
        assertTrue(PlinkGenome.Options.parse(Map.of("cutoff","0.125","boundary","ge")).flag(.125));
    }

    @Test void skipNoEstimableModel() throws Exception {
        var f = new PlinkGenomeIbd();
        for (int i = 4; i < 100; i += 2) f.add(i, 1);
        assertThrows(VariantScoreAnalysis.Unavailable.class, f::mean);
        Files.writeString(keep, "F A\nH M\n");
        run(3, null, null, "--keep", keep.toString());
    }

    @Test void invalidSettingsCannotAdmitEstimates() throws Exception {
        run(2, ".25", null);
        run(2, null, "ge");
        run(2, ".25", "gte");
        run(2, "NaN", "gt");
        run(2, "-0.2", "gt");
        run(2, null, null, "--report", "flagged");
        run(2, null, null, "--mode", "king");
        run(2, null, null, "--min", "0.8", "--max", "0.3");
        run(2, null, null, "--ppc-gap", "-1");
        run(2, null, null, "--parts", "2", "--part", "3");
        run(2, null, null, "--parts", "16", "--part", "1");
        run(2, null, null, "--nonfounders", "maybe");
        run(2, null, null, "--formula", "between");
    }

    @Test void missingInputSkipsAndInvalidBimFails() throws Exception {
        run(3, null, null, "--keep", dir.resolve("absent").toString());
        Path bim = Path.of(prefix + ".bim");
        String src = Files.readString(bim);
        Files.writeString(bim, src.replace("1 rs0", "X rs0"));
        run(2, null, null);
        Files.writeString(bim, src.replace(" 11 A G", " 8 A G"));
        run(2, null, null);
        Files.delete(bim);
        run(3, null, null);
    }
}
