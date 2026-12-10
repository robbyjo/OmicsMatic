/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class KernelShapSummaryCliTest {
    @TempDir Path dir;
    private static final String HEADER = "sample\toutput\tfeature\tshap\tse\n";
    private static final String FULL = HEADER
            + "s2\tlog_odds\ty\t4\tNA\ns1\tlog_odds\tx\t8\tNA\ns1\tlog_odds\tz\t2\tNA\n"
            + "s2\tlog_odds\tx\t-4\tNA\ns1\tlog_odds\ty\t-7\tNA\ns2\tlog_odds\tz\t-2\tNA\n";

    private int run(String name, String values, String... extra) throws Exception {
        Path file = Files.writeString(dir.resolve(name + "-values.tsv"), values);
        var args = new ArrayList<>(List.of("--values",file.toString(),"--out",dir.resolve(name).toString()));
        args.addAll(List.of(extra));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return KernelShapSummaryCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    private List<String> rows(String name) throws Exception {
        var values = Files.readAllLines(dir.resolve(name + "/importance.tsv"));
        return values.subList(1, values.size());
    }

    @Test void addsSignedContributionsWithinPersonBeforeTakingAbsoluteValue() throws Exception {
        var groups = Files.writeString(dir.resolve("groups"),"feature\tgroup\nx\tAxes\ny\tAxes\nz\tAge\n");
        assertEquals(0,run("pooled",FULL,"--feature-groups",groups.toString()));
        assertEquals(List.of("ALL\tlog_odds\tAge\t2\t2.0\t1","ALL\tlog_odds\tAxes\t2\t0.5\t2"), rows("pooled"));
        var strata = Files.writeString(dir.resolve("strata"),"sample\tstratum\ns2\tB\ns1\tA\n");
        assertEquals(0,run("split",FULL,"--feature-groups",groups.toString(),"--strata",strata.toString()));
        assertEquals(List.of("A\tlog_odds\tAge\t1\t2.0\t1","A\tlog_odds\tAxes\t1\t1.0\t2",
                "B\tlog_odds\tAge\t1\t2.0\t1","B\tlog_odds\tAxes\t1\t0.0\t2"),rows("split"));
    }

    @Test void keepsOutputsSeparateAndRanksTiesDeterministically() throws Exception {
        String extra = "q\trisk\tz\t-1\tNA\nq\trisk\ta\t1\t0\nq\trisk\tx\t0\t0\n";
        assertEquals(0,run("raw",FULL+extra));
        assertEquals(List.of("ALL\tlog_odds\tx\t2\t6.0\t1","ALL\tlog_odds\ty\t2\t5.5\t2",
                "ALL\tlog_odds\tz\t2\t2.0\t3","ALL\trisk\ta\t1\t1.0\t1",
                "ALL\trisk\tz\t1\t1.0\t1","ALL\trisk\tx\t1\t0.0\t3"),rows("raw"));
    }

    @Test void invalidInputsDoNotLeavePartialResults() throws Exception {
        assertEquals(2,run("missing",FULL.replace("s1\tlog_odds\tz\t2\tNA\n","")));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Incomplete feature set"));
        assertEquals(2,run("duplicate",FULL+"s2\tlog_odds\tx\t-4\t0\n"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("Duplicate sample/output/feature"));
        assertEquals(2,run("nonfinite",FULL.replace("8\tNA","NaN\tNA")));
        for (String name : List.of("missing","duplicate","nonfinite"))
            assertFalse(Files.exists(dir.resolve(name+"/importance.tsv")));
    }

    @Test void warnsOnSelectedFeaturesAndReportsAnUnassignedParticipant() throws Exception {
        var map = Files.writeString(dir.resolve("subset-map.tsv"),"group\tfeature\nAge\tz\n");
        assertEquals(0,run("subset",FULL,"--feature-groups",map.toString()));
        assertTrue(Files.readString(dir.resolve("subset/WARNINGS.md")).contains("2 distinct input features"));
        assertEquals(List.of("ALL\tlog_odds\tAge\t2\t2.0\t1"),rows("subset"));
        var strata = Files.writeString(dir.resolve("partial"),"sample\tstratum\ns1\tA\n");
        assertEquals(2,run("strata-error",FULL,"--strata",strata.toString()));
        assertTrue(Files.readString(dir.resolve("strata-error/WARNINGS.md")).contains("No stratum supplied for sample s2"));
    }
}
