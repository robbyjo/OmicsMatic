/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscWgsScoresTest {
    @TempDir Path stage;

    private Path dataset(String bim, int... packed) throws IOException {
        Path prefix = stage.resolve("panel");
        Files.writeString(Path.of(prefix + ".fam"), "0 S1 0 0 0 -9\n0 S2 0 0 0 -9\n0 S3 0 0 0 -9\n0 S4 0 0 0 -9\n");
        Files.writeString(Path.of(prefix + ".bim"), bim);
        byte[] bed = new byte[3 + packed.length];
        bed[0] = 0x6c; bed[1] = 0x1b; bed[2] = 1;
        for (int i = 0; i < packed.length; i++) bed[i + 3] = (byte) packed[i];
        Files.write(Path.of(prefix + ".bed"), bed);
        return prefix;
    }

    private List<Map<String,String>> fit(Path prefix, int window) throws IOException {
        Path out = Files.createTempDirectory(stage, "out");
        LdscWgsScores.run(Map.of("bfile", prefix.toString(), "window-bp", "" + window), out, new HashMap<>(), new ArrayList<>());
        try (var table = PhmTables.open(out.resolve("scores.tsv"), "ld_score")) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    @Test void includesBothEndpointsAndSelfAndUsesTotalNCorrection() throws Exception {
        String bim = "22 a 0 10 A G\n22 b 0 20 A C\n22 c 0 31 C T\n";
        // a = [2,2,0,0], b = [2,0,2,0], c = [2,2,0,0]. r_ab=0, corrected r²=-1/4.
        var rows = fit(dataset(bim, 240, 204, 240), 10);
        assertEquals(List.of("2","2","1"), rows.stream().map(r -> r.get("n_snps")).toList());
        assertArrayEquals(new double[]{.75, .75, 1}, rows.stream().mapToDouble(r -> Double.parseDouble(r.get("ld_score"))).toArray(), 1e-14);
        assertTrue(rows.stream().allMatch(r -> r.get("pass_gt_one").equals("false")));
    }

    @Test void missingCallsUseCalledVarianceButDotProductDividesByAllSamples() throws Exception {
        // a = [2,0,missing,missing], b = [2,0,2,0]. r_aa=r_ab=.5 before squaring.
        var rows = fit(dataset("1 a 0 100 A C\n1 b 0 100 G T\n", 92, 204), 0);
        assertEquals("2", rows.get(0).get("called"));
        assertEquals("0.5", rows.get(0).get("allele1_frequency"));
        assertEquals(.125, Double.parseDouble(rows.get(0).get("ld_score")), 1e-14);
        assertEquals(1.0625, Double.parseDouble(rows.get(1).get("ld_score")), 1e-14);
        assertEquals("true", rows.get(1).get("pass_gt_one"));
    }

    @Test void undefinedConstantSiteAffectsNeighborsAndAllMissingHasSourceZeroVector() throws Exception {
        var rows = fit(dataset("1 a 0 1 A C\n1 b 0 2 C G\n1 c 0 9 A G\n", 0, 204, 85), 2);
        for (int i = 0; i < 2; i++) {
            assertEquals("UNDEFINED", rows.get(i).get("status"));
            assertEquals("NA", rows.get(i).get("pass_gt_one"));
        }
        assertEquals("NaN", rows.get(2).get("allele1_frequency"));
        assertEquals("0", rows.get(2).get("called"));
        assertEquals(-.25, Double.parseDouble(rows.get(2).get("ld_score")));
    }

    @Test void chromosomesAndPositionOrderMustMatchOriginalSubmittedProfile() throws Exception {
        Path mixed = dataset("1 a 0 5 A C\n2 b 0 7 T C\n", 240, 240);
        assertThrows(IOException.class, () -> fit(mixed, 5));
        Path unsorted = dataset("1 a 0 7 A C\n1 b 0 5 T C\n", 240, 240);
        assertThrows(IOException.class, () -> fit(unsorted, 5));
    }
}
