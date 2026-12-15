/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RStatsGroupAnovaCliTest {
    @TempDir Path temp;
    private int run(String dest, String... options) {
        var args = new ArrayList<>(List.of("r-stats","group-anova","--out",temp.resolve(dest).toString()));
        args.addAll(List.of(options));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),stream,stream);
        }
    }

    @Test void comparesIdenticalCompleteCasesAndAccountsForEveryExcludedRow() throws Exception {
        Path x = Files.writeString(temp.resolve("x.tsv"),"axis\tcluster\ty\tw\n" +
                "A\tone\t1\t1\nA\ttwo\t6\t1\nA\tone\t3\t1\nA\ttwo\t8\t1\nA\tone\tNA\t1\n" +
                "A\tthree\t900\t0\nNA\tone\t50\t1\nB\tNA\t0\t1\n");
        assertEquals(0,run("f","--input",x.toString(),"--response","y","--group","cluster","--weight","w","--strata","axis"));
        try (var t = MilopyTable.open(temp.resolve("f/anova.tsv"))) {
            var a = t.next();
            assertEquals("A",a.get(t.column("stratum")));
            assertEquals("6",a.get(t.column("input_rows")));
            assertEquals("1",a.get(t.column("missing_rows")));
            assertEquals("1",a.get(t.column("zero_weight_rows")));
            assertEquals("4",a.get(t.column("n")));
            assertEquals("2",a.get(t.column("groups")));
            assertEquals(29,Double.parseDouble(a.get(t.column("null_deviance"))),1e-12);
            assertEquals(4,Double.parseDouble(a.get(t.column("residual_deviance"))),1e-12);
            assertEquals(12.5,Double.parseDouble(a.get(t.column("statistic"))),1e-12);
            assertEquals("no_complete_cases",t.next().get(t.column("status")));
            assertNull(t.next());
        }
        try (var t = MilopyTable.open(temp.resolve("f/groups.tsv"))) {
            assertEquals(2,Double.parseDouble(t.next().get(t.column("mean"))),1e-12);
            assertEquals(7,Double.parseDouble(t.next().get(t.column("mean"))),1e-12);
            assertNull(t.next());
        }
        String warning = Files.readString(temp.resolve("f/WARNINGS.md"));
        assertTrue(warning.contains("missing strata (1)"));
        assertTrue(warning.contains("zero prior weight"));
    }

    @Test void fixedDispersionUsesTheRequestedChiSquareReference() throws Exception {
        Path x = Files.writeString(temp.resolve("q.tsv"),"g\ty\nA\t1\nA\t3\nB\t6\nB\t8\n");
        assertEquals(0,run("q","--input",x.toString(),"--response","y","--group","g","--test","Chisq","--dispersion","1"));
        try (var t=MilopyTable.open(temp.resolve("q/anova.tsv"))) {
            var row=t.next();
            assertEquals("all",row.get(t.column("stratum")));
            assertEquals(25,Double.parseDouble(row.get(t.column("statistic"))),1e-12);
            assertEquals(5.733031437583866e-7,Double.parseDouble(row.get(t.column("p_value"))),1e-16);
        }
    }

    @Test void invalidWeightsAndIncompatibleOptionsDoNotPublishTables() throws Exception {
        Path x = Files.writeString(temp.resolve("bad.tsv"),"g\ty\tw\nA\t2\t-1\n");
        assertEquals(2,run("negative","--input",x.toString(),"--response","y","--group","g","--weight","w"));
        assertTrue(Files.readString(temp.resolve("negative/WARNINGS.md")).contains("Negative weight"));
        assertFalse(Files.exists(temp.resolve("negative/anova.tsv")));
        assertEquals(2,run("ambiguous","--input",x.toString(),"--response","y","--group","g","--test","F","--dispersion","1"));
        assertEquals(3,run("missing","--input",temp.resolve("absent.tsv").toString(),"--response","y","--group","g"));
        assertFalse(Files.exists(temp.resolve("missing/groups.tsv")));
    }
}
