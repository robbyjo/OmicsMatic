/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class GwamaProfileTest {
    @TempDir Path root;
    private static final String HEAD = "trait stratum marker cohort ea nea beta se ldsc_intercept maf lead_q imputation_quality mac\n";
    private static final String FIRST = "AS EUR a f A G .1 .1 1 .001 .0001 .3 100\n";
    private static final String PASS = "AS EUR a a G A .2 .1 4 .001 .0001 .3000001 10\n";
    private static final String SECOND = "AS EUR a b A G -.7 .2 .9 .001 .0001 .7 15\n";
    private static final String REMOVED = "AS EUR a c A G .7 .2 1 .001 .0001 .9 9\n";

    private Path run(int code, String rows, String... flags) throws IOException {
        Path dir = Files.createTempDirectory(root,"pool");
        Path data = dir.resolve("study.tsv.gz"), out = dir.resolve("out");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(data))) {
            gz.write((HEAD + rows).replace(' ', '\t').getBytes(UTF_8));
        }
        var args = new ArrayList<>(List.of("--input",data.toString(),"--model","p074",
                "--scale","log-or","--out",out.toString()));
        Collections.addAll(args,flags);
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            assertEquals(code, GwamaNative.run(args.toArray(String[]::new),stream,stream), messages::toString);
        }
        if (code != 0) {
            assertTrue(messages.toString(UTF_8).contains("FAIL2"));
            for (String file : List.of("results.tsv","contributions.tsv","decisions.tsv"))
                assertFalse(Files.exists(out.resolve(file)));
        }
        return out;
    }

    @Test void qualityFilteringPrecedesReferenceChoiceAndStudyCounts() throws IOException {
        Path out = run(0, FIRST + PASS + SECOND + REMOVED, "--study-qc","true");
        try (var table = PhmTables.open(out.resolve("results.tsv"))) {
            var r = table.getRecords();
            assertEquals(2,r.size());
            assertEquals("G",r.get(0).get("ea"));
            assertEquals(2,Integer.parseInt(r.get(0).get("studies")));
            assertEquals(.45,PhmTables.number(r.get(0),"beta"),1e-13);
            assertEquals(.085,PhmTables.number(r.get(1),"tau2"),1e-13);
        }
        try (var table = PhmTables.open(out.resolve("contributions.tsv"))) {
            var rows = table.getRecords();
            assertEquals(List.of("EXCLUDE_QUALITY","PASS","PASS","EXCLUDE_MAC"),
                    rows.stream().map(r -> r.get("study_qc")).toList());
            assertEquals("NA",rows.get(0).get("fixed_weight"));
            assertEquals(25,PhmTables.number(rows.get(1),"fixed_weight"),1e-12);
            assertEquals(8,PhmTables.number(rows.get(2),"random_weight"),1e-12);
        }
    }

    @Test void emptyAndInsufficientGroupsRemainVisible() throws IOException {
        Path out = run(0,FIRST + REMOVED + PASS.replace("EUR","OTHER"),"--study-qc","true");
        assertEquals(1,Files.readAllLines(out.resolve("results.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No retained markers"));
        try (var table = PhmTables.open(out.resolve("decisions.tsv"))) {
            var d = table.getRecords();
            assertEquals("NO_ELIGIBLE_COHORT",d.get(0).get("reason"));
            assertEquals("INSUFFICIENT_STUDIES",d.get(1).get("reason"));
            assertTrue(d.stream().allMatch(v -> v.get("retained").equals("false")));
        }
    }

    @Test void noImplicitFilterOverrideAndNoDoubleCorrection() throws IOException {
        run(2,FIRST + PASS);
        run(2,FIRST + PASS,"--study-qc","true","--output-lambda","2");
        run(2,FIRST + PASS,"--study-qc","true","--ldsc","false");
        run(2,PASS.replace(" 10\n"," 10.5\n"),"--study-qc","true");
        run(2,PASS.replace(" .3000001 "," 1.1 "),"--study-qc","true");
    }

    @Test void sortedModeSeparatesStrataAndChecksLateFailures() throws IOException {
        String second = (PASS+SECOND).replace(" EUR "," SAS ");
        Path out = run(0,PASS + SECOND + second,"--sorted","true","--study-qc","true");
        assertEquals(5,Files.readAllLines(out.resolve("results.tsv")).size());
        run(2,second + PASS + SECOND,"--sorted","true","--study-qc","true");
        run(2,PASS + SECOND + PASS.replace("EUR a a","EUR b a").replace(" 4 "," 2 "),
                "--sorted","true","--study-qc","true");
    }

    @Test void stableTailsRemainAvailableAfterLegacyProbabilitiesReachZero() throws IOException {
        String rows = PASS.replace(" .2 .1 4 "," 10 .1 4 ") + SECOND.replace(" -.7 .2 "," -30 .2 ");
        Path out = run(0,rows,"--study-qc","true");
        try (var table = PhmTables.open(out.resolve("results.tsv"))) {
            var fixed = table.getRecords().get(0);
            assertEquals(0,PhmTables.number(fixed,"p"));
            assertEquals("Infinity",fixed.get("neg_log10_p"));
            assertTrue(PhmTables.number(fixed,"normal_neg_log10_p") > 4000);
            assertEquals(0,PhmTables.number(fixed,"q_p"));
            assertTrue(PhmTables.number(fixed,"chi2_neg_log10_q_p") > 1000);
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("normal_p"));
    }
}
