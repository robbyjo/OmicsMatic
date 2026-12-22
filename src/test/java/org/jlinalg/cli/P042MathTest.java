/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class P042MathTest {
    @TempDir Path tmp;
    private static final String V = "sample\tseries\tlocus\ttumor_vaf\n";
    private static final String S = "sample\tseries\tmath\n";

    private Path run(int code, String input, String... extras) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"run-"), data = dir.resolve("input.tsv"), out = dir.resolve("out");
        if (input != null) Files.writeString(data, input);
        var args = new ArrayList<>(List.of("p042-somatic-qc","math",
                input != null && input.startsWith(S) ? "--scores" : "--input", data.toString(),
                "--out",out.toString(),"--no-log","--no-config"));
        args.addAll(List.of(extras));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(code,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),bytes::toString);
        }
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            String token = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(warnings.contains(token) && bytes.toString().contains(token));
            assertFalse(Files.exists(out.resolve("scores.tsv")) || Files.exists(out.resolve("summary.tsv")));
            assertFalse(Files.exists(out.resolve("work")));
        } else {
            assertTrue(warnings.contains("18 high") && warnings.contains("22 high"));
            assertTrue(warnings.contains("CancerVision execution is skipped"));
        }
        return out;
    }

    @Test void independentSeriesAndEvenMedian() throws IOException {
        Path out = run(0,V+"a\tx\t1\t0\n"+"a\ty\t1\t.2\n"+"a\tx\t2\t1\n"+"a\ty\t2\t.4\n"
                +"a\ty\t3\t.3\n"+"b\tx\t2\t3e-1\nb\tx\t1\t0.3\n");
        var s = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(List.of("a\tx\t2\t0\t0.5\t0.5\t0.7413\t148.26\t40\tHIGH\tCOMPUTED",
                "a\ty\t3\t0\t0.3\t0.1\t0.14826\t49.42\t40\tHIGH\tCOMPUTED",
                "b\tx\t2\t0\t0.3\t0\t0\t0\t40\tLOW\tCOMPUTED"),s.subList(1,s.size()));
        assertEquals(List.of("x\t2\t40\t1\t1\t0\t0","y\t1\t40\t0\t1\t0\t0"),
                Files.readAllLines(out.resolve("summary.tsv")).subList(1,3));
    }

    @Test void exactBoundaryAndSubDecimal128Difference() throws IOException {
        Path out = run(0,V+"a\tx\t1\t.10826\na\tx\t2\t.14826\na\tx\t3\t.18826\n"
                +"b\tx\t1\t.10826\nb\tx\t2\t.14826\nb\tx\t3\t.18825999999999999999999999999999999999999\n");
        var s = Files.readAllLines(out.resolve("scores.tsv"));
        assertTrue(s.get(1).endsWith("\t40\t40\tHIGH\tCOMPUTED"));
        assertTrue(s.get(2).endsWith("\tLOW\tCOMPUTED"));
        assertEquals("x\t2\t40\t1\t1\t1\t0",Files.readAllLines(out.resolve("summary.tsv")).get(1));
    }

    @Test void unresolvedNoImputationOrImplicitZeroFiltering() throws IOException {
        Path out = run(0,V+"m\tx\t1\t-\nm\tx\t2\t.2\nm\tx\t3\t.4\ns\tx\t1\t.3\n"
                +"z\tx\t1\t0\nz\tx\t2\t0\nz\tx\t3\t.01\n");
        var s = Files.readAllLines(out.resolve("scores.tsv"));
        assertTrue(s.get(1).endsWith("\tUNRESOLVED\tMISSING_VALUE"));
        assertTrue(s.get(2).endsWith("\tUNRESOLVED\tTOO_FEW_LOCI"));
        assertTrue(s.get(3).endsWith("\tUNRESOLVED\tZERO_MEDIAN"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertTrue(Files.readString(run(0,V).resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void suppliedPrecisionAndCustomCutoff() throws IOException {
        Path out = run(0,S+"a\tr\t31.999999999999999999999999\nb\tr\t32\nc\tr\t-\nd\tr\t123.55\n",
                "--cutoff","32");
        assertEquals("r\t4\t32\t1\t2\t1\t1", Files.readAllLines(out.resolve("summary.tsv")).get(1));
        assertTrue(Files.readAllLines(out.resolve("scores.tsv")).get(2).endsWith("32\t32\tHIGH\tSUPPLIED"));
    }

    @Test void invalidRowsLeaveNoTables() throws IOException {
        for (String bad : List.of("-1","NaN","Infinity","1.0000000000000001","1e-50000000","1,2",""," 0.3"))
            run(2,V+"a\tx\t1\t0.3\na\tx\t2\t"+bad+"\n");
        run(2,V+"a\tx\t1\t.3\na\tx\t1\t.4\n");
        run(2,V+"a b\tx\t1\t.4\n");
        run(2,S+"a\tx\t-\na\tx\t3\n");
        run(2,S+"a\tx\t148.261\n");
        run(2,S,"--input","x");
        run(2,S,"--cutoff","0");
        run(2,"other header\n");
    }

    @Test void missingFileSkips() throws IOException {
        run(3,null);
    }
}
