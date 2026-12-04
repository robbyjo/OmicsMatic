/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.nio.file.*;
import org.jlinalg.mr.CauseComparison;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CauseMrCliTest {
    @TempDir Path dir;
    @Test void pairedDifferencesAndPublishedModelOrders() throws Exception {
        var moments = new CauseComparison.Paired();
        for (double d : new double[]{-1,0,-2}) moments.add(d);
        var est = moments.estimate();
        assertEquals(-3,est.delta()); assertEquals(Math.sqrt(3),est.se(),1e-15);
        Path table=dir.resolve("table.tsv");
        Files.writeString(table,"id\tmodel1\tmodel2\tz\nDCM\tcausal\tsharing\t2.38370169956652\n"
                +"MDD\tsharing\tcausal\t-7.41291977521477\nMDD\tnull\tcausal\t-10.0465\n");
        Path result=dir.resolve("result");
        assertEquals(0,CauseMrCli.run(new String[]{"--replay",table.toString(),"--out",result.toString()},System.out,System.err));
        var rows=Files.readAllLines(result.resolve("results/comparisons.tsv"));
        assertEquals(0.00856974457571659,Double.parseDouble(rows.get(1).split("\t")[6]),1e-15);
        assertTrue(Double.parseDouble(rows.get(2).split("\t")[6])<1e-12);
        assertTrue(rows.get(3).endsWith("\tNA"));
    }
    @Test void disagreementAndMissingRuntimeWithholdResults() throws Exception {
        Path table=dir.resolve("invalid.tsv");
        Files.writeString(table,"id\tmodel1\tmodel2\tdelta_elpd\tse_delta_elpd\tz\nx\tcausal\tsharing\t2\t1\t-2\n");
        Path bad=dir.resolve("bad");
        assertEquals(2,CauseMrCli.run(new String[]{"--replay",table.toString(),"--out",bad.toString()},System.out,System.err));
        assertFalse(Files.exists(bad.resolve("results")));
        Path skipped=dir.resolve("skip");
        assertEquals(3,CauseMrCli.run(new String[]{"--merged",table.toString(),"--variants",table.toString(),"--rscript",
                dir.resolve("absent").toString(),"--out",skipped.toString()},System.out,System.err));
        assertFalse(Files.exists(skipped.resolve("results")));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("SKIPPED"));
    }
}
