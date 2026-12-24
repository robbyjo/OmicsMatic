/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MetalInfluenceTest {
    @TempDir Path dir;

    private Path write(String name, String contents) throws IOException {
        return Files.writeString(dir.resolve(name),contents);
    }

    private void study(String name, String rows) throws IOException {
        write(name,MetalNative.INPUT + "\n" + rows.replace(' ','\t'));
    }

    private Path run(int code, String scheme, String... extra) throws IOException {
        Path out = dir.resolve("new-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("--cohorts",dir.resolve("list").toString(),
                "--scheme",scheme,"--out",out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,MetalNative.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (code != 0) {
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("analysis-1")));
            assertFalse(Files.exists(out.resolve("runs.tsv")));
        }
        return out;
    }

    @Test void canonicalOrientationAndHeterogeneityFollowRetainedInputs() throws IOException {
        study("first","x A C 4 - 500 1 - +\n");
        study("second","x T G -1 - 400 1 - +\n");
        study("third","x C A 1 - 400 1 - +\n");
        write("list","analysis\tcohort\tfile\na\tA\tfirst\na\tB\tsecond\na\tC\tthird\n");
        Path out = run(0,"stderr","--leave-one-out","true");
        var panel = out.resolve("analysis-1/panel-1");
        try (var data = PhmTables.open(panel.resolve("comparison.tsv"))) {
            var x = data.getRecords().get(0);
            assertEquals("a",x.get("Allele1"));
            assertEquals("c",x.get("Allele2"));
            assertEquals("true",x.get("sign_change"));
            assertEquals(-1,PhmTables.number(x,"retained_effect"),1e-14);
            assertEquals(-5./3,PhmTables.number(x,"delta_effect"),1e-14);
            assertEquals(-Math.sqrt(2)-2/Math.sqrt(3),PhmTables.number(x,"delta_z"),1e-14);
            assertEquals(50./3,PhmTables.number(x,"full_Q"),1e-12);
            assertEquals(88,PhmTables.number(x,"full_I2"),1e-12);
            assertEquals(0,PhmTables.number(x,"retained_Q"));
            assertEquals(0,PhmTables.number(x,"retained_I2"));
        }
        try (var data = PhmTables.open(panel.resolve("primary.tsv"))) {
            assertEquals("t",data.getRecords().get(0).get("Allele1"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("strand complements"));
    }

    @Test void namedRolesFollowTheCohortWhenIndicesChange() throws IOException {
        study("A","x A C 1 - 100 .1 .3 +\n");
        study("B","x A C 1 - 100 .1 - +\n");
        study("C","x A C 1 - 100 .1 .5 +\ny A C 1 - 100 .1 .7 +\n");
        write("list","analysis\tcohort\tfile\na\tA\tA\na\tB\tB\na\tC\tC\n");
        Path ref = write("ref","MARKER\tALLELE1\tALLELE2\tFREQ\tSTRAND\nx\tC\tA\t.8\t+\n");
        Path out = run(0,"stderr","--leave-one-out","true","--frequency-cohort","B",
                "--frequency-map",ref.toString(),"--singleton-cohort","C");
        Path first = out.resolve("analysis-1/panel-1");
        try (var data = PhmTables.open(first.resolve("downstream.tsv"))) {
            var rows = data.getRecords();
            assertEquals(1, rows.size());
            assertEquals(.35,PhmTables.number(rows.get(0),"Freq1"),1e-14);
        }
        assertFalse(Files.exists(out.resolve("analysis-1/panel-3/downstream.tsv")));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("Frequency cohort omitted") && warnings.contains("Singleton cohort omitted"));
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains(FollowupSupport.hash(ref)));
        run(2,"stderr","--singleton-cohort","absent");
        run(2,"stderr","--frequency-cohort","B");
        run(3,"stderr","--frequency-cohort","B","--frequency-map",dir.resolve("missing").toString());
    }

    @Test void rejectInvalidTablesAndUnavailablePostControl() throws IOException {
        study("A","x A C 1 - 100 .1 .3 +\n");
        for (String row : List.of("a\tA\tA\t1,2","a\tA\tA\t","a\tA\tA\tbad","a\tA\t A\toff")) {
            write("list","analysis\tcohort\tfile\tgc\n"+row+"\n");
            run(2,"stderr");
        }
        write("list","analysis\tcohort\tfile\tgc\na\tA\tA\toff\n");
        run(2,"stderr","--gc","off");
        run(2,"stderr","--leave-one-out","true");
        run(2,"stderr","--post-gc","-5");
    }

    @Test void singleRemainingCohortHasNoOverlapFit() throws IOException {
        study("A","x A C + .8 100 - - +\ny A C - .7 100 - - +\n");
        study("B","x A C + .9 200 - - +\ny A C - .6 200 - - +\n");
        write("list","analysis\tcohort\tfile\na\tA\tA\na\tB\tB\n");
        Path root = run(0,"samplesize","--overlap","on","--leave-one-out","true");
        assertTrue(Files.exists(root.resolve("analysis-1/full/overlap.tsv")));
        assertFalse(Files.exists(root.resolve("analysis-1/panel-1/overlap.tsv")));
        assertTrue(Files.readString(root.resolve("WARNINGS.md")).contains("One study remains"));
        try (var rows = PhmTables.open(root.resolve("analysis-1/panel-1/primary.tsv"))) {
            for (var row : rows) assertEquals(200,PhmTables.number(row,"Weight"));
        }
    }

    @Test void invalidOverlapAfterExclusionDiscardsTheValidBaseline() throws IOException {
        study("A","x A C + .8 100 - - +\ny A C - .7 100 - - +\n");
        study("B","x A C + .9 200 - - +\n");
        study("C","y A C - .6 200 - - +\n");
        write("list","analysis\tcohort\tfile\na\tA\tA\na\tB\tB\na\tC\tC\n");
        Path exclude = write("exclude","analysis\tpanel\texclude\na\tsplit\tA\n");
        Path out = run(2,"samplesize","--overlap","on","--exclusions",exclude.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("a / split"));
    }
}
