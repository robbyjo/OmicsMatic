/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FrequencyAuditTest {
    @TempDir Path tmp;
    private static final String HEADER = "gene\tdiscovery_n\tdiscovery_carriers\tcomparison_percent\treported_p\n";
    private static final String FIRST = "A\t4\t1\t25.00\tNA\n";

    private Path run(int code, String source, String content, String... options) throws IOException {
        Path root = Files.createTempDirectory(tmp,"case");
        Path input = root.resolve("input.tsv"), out = root.resolve("out");
        if (content != null) Files.writeString(input,content);
        var args = new ArrayList<>(List.of("recurrence-audit","--source",source,
                "--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            assertEquals(code,CloneTrackingCli.run(args.toArray(String[]::new),log,log),buffer::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertFalse(Files.exists(out.resolve("work")));
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(buffer.toString().contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            try (var files = Files.list(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static List<String> rows(Path out, String name) throws IOException {
        var lines = Files.readAllLines(out.resolve(name+".tsv"));
        return lines.subList(1,lines.size());
    }

    @Test void precisionAndHalfOpenRoundingIntervals() throws IOException {
        var out = run(0,"table",HEADER+FIRST+"B\t4\t1\t25\tNA\nC\t4\t1\t0\tNA\nD\t4\t1\t100\tNA\n",
                "--comparison-n","200","--scan-max","201");
        // 49/200 is exactly 24.5%. 51/200 is 25.5% and rounds up to 26%.
        var counts = rows(out,"counts");
        assertEquals(4,counts.size());
        assertTrue(counts.contains("A\t200\t25.00\t2\t50\t50\t1\tUNIQUE"));
        assertTrue(counts.contains("B\t200\t25\t0\t49\t50\t2\tAMBIGUOUS"));
        assertTrue(counts.contains("C\t200\t0\t0\t0\t0\t1\tUNIQUE"));
        assertTrue(counts.contains("D\t200\t100\t0\t199\t200\t2\tAMBIGUOUS"));
        var scan = rows(out,"denominators");
        assertEquals(201,scan.size());
        assertEquals("1\t4\t2\t2\t0\t2",scan.get(0));
        assertEquals("200\t4\t4\t2\t2\t0",scan.get(199));
        assertEquals("201\t4\t3\t0\t3\t1",scan.get(200));
        assertTrue(rows(out,"labels").isEmpty());
        assertTrue(rows(out,"matches").isEmpty());
    }

    @Test void sensitivityNeverChangesPrimaryCounts() throws IOException {
        String table = HEADER + "A\t4\t4\t25.00\tNA\nB\t4\t2\t0.00\tNA\n";
        var primary = run(0,"table",table,"--comparison-n","201,200");
        var relaxed = run(0,"table",table,"--comparison-n","201,200","--relax-decimals","0");
        assertEquals(201,rows(primary,"denominators").size());
        assertEquals(rows(primary,"counts"),rows(relaxed,"counts"));
        assertTrue(rows(primary,"sensitivity").isEmpty());
        assertTrue(rows(relaxed,"counts").contains("A\t201\t25.00\t2\tNA\tNA\t0\tINCOMPATIBLE"));
        assertTrue(rows(relaxed,"counts").contains("A\t200\t25.00\t2\t50\t50\t1\tUNIQUE"));
        assertFalse(Files.readString(relaxed.resolve("WARNINGS.md")).isBlank());
        var alternatives = rows(relaxed,"sensitivity");
        assertEquals(2,alternatives.size());
        for (int i=0; i<2; i++) {
            int k = 50+i;
            String[] row = alternatives.get(i).split("\t");
            assertEquals("A\t4\t4\t201\t25\t0\t"+k,String.join("\t",Arrays.copyOf(row,7)));
            assertEquals(100.0*(201-k)/201,Double.parseDouble(row[7]),1e-12);
            // The sole table this unlikely has all four discovery subjects among k+4 carriers.
            double p = (k+4.0)*(k+3)*(k+2)*(k+1)/(205.0*204*203*202);
            assertEquals(p,Double.parseDouble(row[8]),1e-13);
        }
        assertTrue(rows(run(0,"table",table,"--comparison-n","200,201","--relax-decimals","0"),
                "sensitivity").isEmpty());
    }

    @Test void strictThresholdAndJointAgreementAreSeparate() throws IOException {
        // For 3/6 versus k/4, both endpoints have two-sided P exactly 1/5.
        var out = run(0,"table",HEADER+"A\t6\t3\t100\t<0.2\nB\t6\t3\t100\t<0.201\n"
                +"C\t6\t3\t50\t0.2\n","--comparison-n","4");
        var labels = rows(out,"labels");
        assertEquals(3,labels.size());
        assertTrue(labels.contains("A\t6\t3\t4\t<0.2\t0\t0\tNA"));
        assertTrue(labels.contains("B\t6\t3\t4\t<0.201\t2\t1\tNA"));
        assertTrue(labels.contains("C\t6\t3\t4\t0.2\t2\t0\tNA"));
        var matches = rows(out,"matches");
        assertEquals(4,matches.size());
        var flags = new TreeMap<String,String>();
        for (String line : matches) {
            String[] row = line.split("\t");
            assertEquals(0.2,Double.parseDouble(row[3]),1e-14);
            flags.put(row[0]+row[2],row[4]);
        }
        assertEquals(Map.of("B0","0","B4","1","C0","0","C4","0"),flags);
    }

    @Test void printedProbabilityRoundsUpAtExactHalf() throws IOException {
        // P(3/7 versus 0/3) = (1 + 21 + 35) / 120 = 0.475 exactly.
        var out = run(0,"table",HEADER+"A\t7\t3\t0\t0.48\nB\t7\t3\t0\t0.47\n",
                "--comparison-n","3");
        var labels = rows(out,"labels");
        assertTrue(labels.contains("A\t7\t3\t3\t0.48\t1\t1\tNA"));
        assertTrue(labels.contains("B\t7\t3\t3\t0.47\t0\t0\tNA"));
    }

    @Test void malformedRowsFailWithoutPartialResults() throws IOException {
        for (String bad : List.of(FIRST, "B\t4\t5\t25\tNA\n", "B\t0\t0\t25\tNA\n",
                "B\t4\t1\t101\tNA\n","B\t4\t1\t25%\tNA\n","B\t4\t1\t25.0000001\tNA\n",
                "B\t4\t1\t25\t1.1\n","B\t4\t1\t25\tNaN\n","B\t4\t1\t25\n"))
            run(2,"table",HEADER+FIRST+bad,"--comparison-n","4");
        run(2,"table","invalid\n"+FIRST,"--comparison-n","4");
    }

    @Test void rejectInvalidDenominatorsAndConflictingSources() throws IOException {
        for (String value : List.of("0","4,4","4.5","4,x"))
            run(2,"table",HEADER+FIRST,"--comparison-n",value);
        run(2,"table",HEADER+FIRST,"--comparison-n","4,8","--scan-max","7");
        run(2,"r006",HEADER+FIRST,"--comparison-n","4");
        run(2,"r006",HEADER+FIRST);
    }

    @Test void missingInputSkipsWithoutTables() throws IOException {
        run(3,"table",null,"--comparison-n","4");
        run(3,"r006",null);
    }
}
