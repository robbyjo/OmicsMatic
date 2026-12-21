/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscAnnotationInputTest {
    @TempDir Path dir;
    private static final String PLAN = "family\tfamily_size\ttrait\tannotation\tformat\tpath\n";
    private static final String ROW = "f\t1\tt\tpeak\tnative\tinput.tsv\n";

    private Path models(String plan, String test, int expected) throws Exception {
        Path file = Files.writeString(dir.resolve("plan.tsv"), PLAN + plan);
        Path out = dir.resolve("out-" + test);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(expected, LdscToolsCli.run(new String[]{"annotations", "--models", file.toString(),
                    "--test", test, "--correction", "bh", "--out", out.toString()}, stream, stream),
                    bytes.toString());
        }
        assertEquals(expected == 0, Files.exists(out.resolve("tests.tsv")));
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("families.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    @Test void selectNativeAndOriginalRowsInPlanOrder() throws Exception {
        Path a = Files.writeString(dir.resolve("a.results"),
                "Category\tCoefficient\tCoefficient_std_error\tCoefficient_z-score\tEnrichment_p\n"
                + "baseL2_0\t0\t1\t0\tNA\npeakL2_1\t1\t0.25\t4\t0.2\n");
        Path b = Files.writeString(dir.resolve("overlap-summary.tsv"),
                "annotation\tcoefficient\tcoefficient_se\tcoefficient_z\tenrichment_p\tenrichment_log_p\n"
                + "background\t0\t1\t0\tNA\tNA\npeak\t-2\t1\t-2\t0.01\t-4.605170185988091\n");
        String plan = "f\t2\ttrait1\tpeakL2_1\tldsc\ta.results\n"
                + "f\t2\ttrait2\tpeak\tnative\toverlap-summary.tsv\n"
                + "g\t1\ttrait1\tpeakL2_1\tldsc\ta.results\n";
        for (String test : new String[]{"z","coefficient","enrichment"}) {
            Path out = models(plan, test, 0);
            var lines = Files.readAllLines(out.resolve("tests.tsv"));
            assertEquals(4, lines.size());
            assertTrue(lines.get(1).startsWith("f\t2\ttrait1\tpeakL2_1\t"));
            assertTrue(lines.get(2).startsWith("f\t2\ttrait2\tpeak\t"));
            assertTrue(lines.get(3).startsWith("g\t1\ttrait1\tpeakL2_1\t"));
            boolean enrichment = test.equals("enrichment");
            assertTrue(lines.get(1).endsWith("\t" + !enrichment));
            assertTrue(lines.get(2).endsWith("\t" + enrichment));
            assertTrue(lines.get(3).endsWith("\t" + !enrichment));
            String manifest = Files.readString(out.resolve("manifest.yaml"));
            for (Path p : new Path[]{a, b, dir.resolve("plan.tsv")})
                assertTrue(manifest.contains(FollowupSupport.hash(p)));
        }
    }

    @Test void coefficientFileDoesNotImplyOtherTests() throws Exception {
        Files.writeString(dir.resolve("input.tsv"), "annotation\tcoefficient\tcoefficient_se\tcoefficient_allocation\npeak\t2\t1\t0.24\n");
        models(ROW, "coefficient", 0);
        models(ROW, "z", 2);
        models(ROW, "enrichment", 2);
        models(ROW, "coefficient-p", 2);
    }

    @Test void missingFileSkipsWholeFamily() throws Exception {
        Files.writeString(dir.resolve("input.tsv"), "annotation\tcoefficient_z\npeak\t5\n");
        models(ROW + "g\t1\ts\tpeak\tnative\tmissing.tsv\n", "z", 3);
    }

    @Test void noGuessingOfCategoryOrTrait() throws Exception {
        Path file = Files.writeString(dir.resolve("input.tsv"), "annotation\tcoefficient_z\npeakL2_1\t2\n");
        models(ROW, "z", 2);
        Files.writeString(file, "annotation\tcoefficient\tcoefficient_se\npeak\t2\t1\npeak\t1\t1\n");
        models(ROW, "coefficient", 2);
        Files.writeString(file, "annotation\tenrichment_p\npeak\t0.01\n");
        models(ROW + "g\t1\tother\tpeak\tnative\tinput.tsv\n", "enrichment", 2);
    }
}
