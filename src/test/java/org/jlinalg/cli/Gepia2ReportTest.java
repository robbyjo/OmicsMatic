/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Gepia2ReportTest {
    @TempDir Path dir;
    static final String HEADER="cohort\tfeature\tr\tp\tr_half_width\tp_half_width\tp_mode\n";

    int run(String input,String dest) throws Exception {
        Path in=dir.resolve(dest+".tsv");
        Files.writeString(in,HEADER+input);
        return Gepia2Report.run(new String[]{"audit-report","--input",in.toString(),"--min-n","3",
                "--max-n","10","--out",dir.resolve(dest).toString()},System.out,System.err);
    }

    @Test void inverseIncludesExactBoundaryAndCensoredRanges() throws Exception {
        assertEquals(0,run("A\tone\t0.5\t0.5\t0\t0\trounded\nA\ttwo\t-0.5\t0.5\t0\t0\tupper-bound\n"
                          +"B\tzero\t0\t1\t0\t0\trounded\nB\tperfect\t-1\t0\t0\t0\trounded\n","fit"));
        var intervals=Files.readAllLines(dir.resolve("fit/intervals.tsv"));
        assertTrue(intervals.get(1).endsWith("\t4\t4\t1\tfalse\tfalse"));
        assertTrue(intervals.get(2).endsWith("\t4\t10\t7\tfalse\ttrue"));
        assertEquals(List.of("cohort\treported_rows\tshared_n_min\tshared_n_max\tcount","A\t2\t4\t4\t1","B\t2\t3\t10\t8"),
                     Files.readAllLines(dir.resolve("fit/cohorts.tsv")));
    }

    @Test void compatibleRowsCanHaveNoCommonSize() throws Exception {
        assertEquals(0,run("A\tone\t0.5\t0.5\t0\t0\trounded\nA\ttwo\t0.5\t0.39\t0\t0.01\trounded\n","mutual"));
        assertTrue(Files.readAllLines(dir.resolve("mutual/cohorts.tsv")).get(1).endsWith("\tNA\tNA\t0"));
    }

    @Test void rejectsMalformedAndDuplicateRows() throws Exception {
        assertEquals(2,run("C\tX\tNaN\t0.1\t0\t0\trounded\n","nan"));
        assertEquals(2,run("C\tX\t0.1\t0.1\t0\t0.03\tupper-bound\n","mode"));
        assertEquals(2,run("C\tX\t0.1\t0.1\t0\t0\trounded\n".repeat(2),"dup"));
    }
}
