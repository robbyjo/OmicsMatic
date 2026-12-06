package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SnpAdNativeTest {
    @TempDir Path root;
    Path sites, priors;
    Map<String,String> options = new HashMap<>();

    @BeforeEach void parameters() throws Exception {
        double[][] rates = {{.97,.01,.01,.01},{.01,.75,.01,.23},{.01,.01,.96,.02},{.02,.01,.01,.96}};
        StringBuilder out = new StringBuilder();
        for (int id = 0; id < 2; id++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++)
            out.append(id).append(' ').append("ACGT".charAt(a)).append(' ').append("ACGT".charAt(b))
                    .append(' ').append(id == 0 ? rates[a][b] : a == b ? 1 : 0).append('\n');
        options.put("errors", Files.writeString(root.resolve("errors"), out).toString());
        sites = Files.writeString(root.resolve("sites"), "1 1 A A:+:0\n1 2 G C:-:0 T:-:0\n"
                + "1 3 N G:+:0 A:+:0 G:-:0\n1 4 T T:+:1\n");
        priors = Files.writeString(root.resolve("priors"), "0.24,0.24,0.24,0.24,0.007,0.008,0.005,0.006,0.008,0.006\n");
        options.put("input", sites.toString());
        options.put("priors", priors.toString());
    }

    private List<String> rows() throws Exception {
        try (var lines = Files.lines(root.resolve("calls.vcf"))) {
            return lines.filter(s -> !s.startsWith("#")).toList();
        }
    }

    @Test void exactOriginalForwardReverseStrandsNReferenceAndZeroEmission() throws Exception {
        var m = SnpAdNative.run("call", options, root);
        assertEquals(4L, m.get("sites_called"));
        assertEquals(7L, m.get("read_observations"));
        assertFalse(((List<?>)m.get("warnings")).isEmpty());
        assertEquals(List.of(
                "1\t1\t.\tA\t.\t11\t.\t.\tGT:DP:A:C:G:T:PP:GQ\t0/0:1:1,0:0,0:0,0:0,0:0,20,20,17,19,18,20,36,33,34:17",
                "1\t2\t.\tG\tT\t2\t.\t.\tGT:DP:A:C:G:T:PP:GQ\t1/1:2:0,0:0,1:0,0:0,1:21,5,24,5,21,37,24,24,5,24:0",
                "1\t3\t.\tN\tG\t5\t.\t.\tGT:DP:A:C:G:T:PP:GQ\t1/1:3:1,0:0,0:1,1:0,0:20,40,2,37,39,5,40,24,53,22:3",
                "1\t4\t.\tT\t.\t14\t.\t.\tGT:DP:A:C:G:T:PP:GQ\t0/0:1:0,0:0,0:0,0:1,0:0,0,0,0,0,0,20,0,18,19:0"), rows());
    }

    @Test void officialGlAndLogPosteriorsUseDistinctAlgorithmsAndAlleleOrders() throws Exception {
        options.put("gl", "true");
        SnpAdNative.run("call", options, root);
        assertTrue(rows().get(0).endsWith("0,26,26,23,25,24,26,42,39,40:23:-0.01,-0.31,-2.00,-0.31,-2.00,-2.00,-0.31,-1.82,-1.82,-1.70"));
        assertTrue(rows().get(1).contains("\tG\tT,A,C\t2\t"));
        assertTrue(rows().get(2).endsWith("1.00,1.00,1.00,1.00,1.00,1.00,1.00,1.00,1.00,1.00"));
        options.remove("gl");
        options.put("pplog", "true");
        SnpAdNative.run("call", options, root);
        assertTrue(rows().get(0).endsWith("-0.0812117,-4.65592,-4.65592,-3.96278,-4.29883,-4.1653,-4.62515,-8.3448,-7.65165,-7.93934:17"));
    }

    @Test void referenceBiasAndFittedZeroPriorsAreExplicit() throws Exception {
        options.put("ref-bias", "0.2");
        SnpAdNative.run("call", options, root);
        assertTrue(rows().get(0).endsWith("0,20,20,17,17,17,19,36,33,35:17"));
        Files.writeString(priors, "0.24,0.24,0.24,0.24,0.007,0.008,0.005,0.006,0.008,0\n");
        assertTrue(assertThrows(IOException.class, () -> SnpAdNative.run("call", options, root)).getMessage().contains("set-zero-priors"));
        options.put("set-zero-priors", "0.006");
        SnpAdNative.run("call", options, root);
        assertTrue(rows().get(0).endsWith("0,20,20,17,17,17,19,36,33,35:17"));
    }

    @Test void errorsPointToTheObservationProfileAndUncoveredSitesAreSkipped() throws Exception {
        Files.writeString(sites, "1 2 G\n1 3 G A:+:1 C:+:1 G:+:1\n");
        assertTrue(assertThrows(IOException.class, () -> SnpAdNative.run("call", options, root)).getMessage().contains("Every genotype is impossible"));
        Files.writeString(sites, "1 2 G\n1 3 G A:+:256\n");
        assertTrue(assertThrows(IOException.class, () -> SnpAdNative.run("call", options, root)).getMessage().contains("255"));
        Files.writeString(sites, "1 2 G\n1 3 G A:+:0\n");
        assertEquals(1L, SnpAdNative.run("call", options, root).get("uncovered_sites_skipped"));
    }
}
