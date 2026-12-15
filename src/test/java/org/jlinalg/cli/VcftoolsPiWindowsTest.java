/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VcftoolsPiWindowsTest {
    @TempDir Path temp;
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";
    private static final String DATA = """
            1	1	a	A	C,G	.	PASS	.	GT	0|1	1/.	2/2
            1	2	b	A	C	.	PASS	.	GT	./1	1/1	1/.
            1	3	c	A	C	.	PASS	.	DP:GT	3:0/0	4:1/1	0:./.
            1	4	d	A	C	.	PASS	.	GT	0/0	.	1/1
            1	5	e	A	C	.	PASS	.	GT	0/0	0/1	0/0
            1	8	f	A	C	.	PASS	.	GT	./.	.|.	./.
            2	2	g	A	.	.	PASS	.	GT	0/0	0/0	0/0
            """;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String name, String body, String... flags) throws Exception {
        Path input = temp.resolve(name + ".vcf");
        Files.writeString(input, HEADER + body);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", temp.resolve(name).toString()));
        args.addAll(List.of(flags));
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            return VcftoolsPiWindows.run(args.toArray(String[]::new), stream, stream);
        }
    }

    private void checkRows(String name, long[][] expected, double... pi) throws Exception {
        var rows = Files.readAllLines(temp.resolve(name).resolve("windows.tsv"));
        assertEquals("CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tPI", rows.get(0));
        assertEquals(expected.length, rows.size() - 1);
        for (int i = 0; i < expected.length; i++) {
            String[] fields = rows.get(i + 1).split("\t");
            for (int j = 0; j < 4; j++) assertEquals(expected[i][j], Long.parseLong(fields[j]));
            assertEquals(pi[i], Double.parseDouble(fields[4]), 1e-13);
        }
    }

    @Test void overlappingWindowsUseCalledAllelesAtPolymorphicSitesAndFullFixedPositions() throws Exception {
        assertEquals(0, run("all", DATA, "--window", "4", "--step", "2"));
        checkRows("all", new long[][]{{1,1,4,2},{1,3,6,2},{1,5,8,1}},
                24.0/92, 18.0/102, 10.0/120);
        assertTrue(Files.readString(temp.resolve("all/WARNINGS.md")).contains("Skipped 1"));
    }

    @Test void onlySelectedSamplesDeterminePloidyAndVariants() throws Exception {
        Path keep = temp.resolve("keep.txt");
        Files.writeString(keep, "S1\nS3\n");
        assertEquals(0, run("subset", DATA, "--window", "4", "--step", "2", "--keep", keep.toString()));
        checkRows("subset", new long[][]{{1,1,4,2},{1,3,6,1}}, 18.0/48, 8.0/48);
        assertFalse(Files.exists(temp.resolve("subset/WARNINGS.md")));
    }

    @Test void contigEndsKeepFullWidthAndDistantCoordinatesStaySparse() throws Exception {
        String rows = "1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0\n"
                + "2\t2147483647\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0\n";
        assertEquals(0, run("sparse", rows, "--window", "20", "--step", "22"));
        checkRows("sparse", new long[][]{{1,1,20,1},{2,2147483641L,2147483660L,1}}, 1.0/60, 1.0/60);
    }

    @Test void allFixedAndExplicitlyUncalledSitesYieldOnlyAHeader() throws Exception {
        String rows = "1\t11\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\t./1\t1|1\n"
                + "1\t12\t.\tA\tC\t.\tPASS\t.\tGT\t./.\t./.\t./.\n";
        assertEquals(0, run("fixed", rows, "--window", "4"));
        checkRows("fixed", new long[0][]);
        assertTrue(Files.readString(temp.resolve("fixed/WARNINGS.md")).contains("header only"));
    }

    @Test void omittedGtIsDiploidMissingWhereALiteralDotHasUnspecifiedPloidy() throws Exception {
        String rows = "1\t1\ta\tA\tC\t.\tPASS\t.\tDP\t10\t10\t10\n"
                + "1\t2\tb\tA\tC\t.\tPASS\t.\tDP:GT\t10:0/1\t10\t10:1/1\n"
                + "1\t3\tc\tA\tC\t.\tPASS\t.\tGT\t0/1\t.\t1/1\n";
        assertEquals(0, run("implicit", rows, "--window", "4"));
        checkRows("implicit", new long[][]{{1,1,4,1}}, 6.0/(12+3*30));
        assertTrue(Files.readString(temp.resolve("implicit/WARNINGS.md")).contains("Skipped 1"));
    }

    @Test void invalidOrUnsupportedGenotypesCannotPublishPartialEstimates() throws Exception {
        String prefix = "1\t5\tx\tA\tC\t.\tPASS\t.\tGT\t0/0\t";
        assertEquals(2, run("polyploid", prefix+"0/1/1\t0/0\n", "--window", "4"));
        assertTrue(Files.readString(temp.resolve("polyploid/WARNINGS.md")).contains("Polyploid"));
        assertFalse(Files.exists(temp.resolve("polyploid/windows.tsv")));
        assertEquals(2, run("allele", prefix+"0/2\t0/0\n", "--window", "4"));
        assertFalse(Files.exists(temp.resolve("allele/windows.tsv")));
    }
}
