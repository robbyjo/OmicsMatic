/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class ColocMspaTest {
    @TempDir Path dir;
    private static final String POST = "group\tcomparison\th0\th1\th2\th3\th4\n";
    private static final String WIN = "group\tcomparison\twinner\n";
    private static final String W = "group\tcomparison\tdetections\n";
    private static final String SIG = "group\tcomparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4"
            + "\th4_over_h3\th4_given_h3_or_h4\tdecision\n";

    private Path run(int expected, String format, String source, String option, String roster) throws Exception {
        Path dest = dir.resolve("result"), file = dir.resolve("input.tsv.gz");
        if (source != null) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
                stream.write(source.getBytes(StandardCharsets.UTF_8));
            }
        }
        var args = new ArrayList<>(List.of("mspa","--format",format,"--summary",file.toString(),"--out",dest.toString()));
        if (option != null) {
            if (roster != null) Files.writeString(dir.resolve("list"),roster);
            args.addAll(List.of(option,dir.resolve("list").toString()));
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            int code = ColocSignalsCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,log.toString());
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            for (String name : List.of("peptides","scores","replication","weights","published"))
                assertFalse(Files.exists(dest.resolve(name+".tsv")));
        }
        return dest;
    }

    @Test void separateGroupsUseDetectionWeightsAndNotPosteriorMeans() throws Exception {
        Path d = run(0,"posterior",POST+"g\ta\t0\t.7\t0\t.1\t.2\ng\tb\t0\t.1\t0\t.3\t.6\n"
                +"x\tc\t0\t0\t0\t1\t0\ng\td\t.2\t.2\t.1\t.3\t.2\n",
                "--weights",W+"g\td\t3\ng\tb\t2\nx\tc\t1\ng\ta\t5\n");
        var lines = Files.readAllLines(d.resolve("scores.tsv"));
        assertEquals("g\t3\t10\t0\t5\t0\t3\t2\t0.3\t0.2\t0.5",lines.get(1));
        assertEquals("x\t1\t1\t0\t0\t0\t1\t0\t1\t0\t1",lines.get(2));
        assertTrue(Files.readString(d.resolve("peptides.tsv")).contains("g\ta\t5\tH1\t.7"));
    }

    @Test void signalsUseTheWinnerEvenIfTheBatchThresholdFailed() throws Exception {
        Path d = run(0,"signals",SIG+"g\tp\t0\t0\t3\t0\t0\t.1\t.2\t.7\t3.5\t.7777777777777778\tFAIL\n",
                "--weights",W+"g\tp\t31\n");
        assertTrue(Files.readString(d.resolve("scores.tsv")).contains("g\t1\t31\t0\t0\t0\t0\t31\t0\t1\t1"));
    }

    @Test void concordanceRequiresAlignedNonzeroEffects() throws Exception {
        Path d = run(0,"winners",WIN+"g\ta\tH4\ng\tb\tH4\ng\tc\tH4\ng\td\tH2\n","--joint",
                "group\tcomparison\tjoint_p\tbeta1\tbeta2\n"
                +"g\ta\t2e-11\t-2\t-1\ng\tb\t0\t1\t-1\ng\tc\t1e-30\t1\t0\ng\td\t1e-80\t1\t1\n");
        var rows = Files.readAllLines(d.resolve("replication.tsv"));
        assertTrue(rows.get(1).endsWith("true\ttrue\tREPLICATED"));
        assertTrue(rows.get(2).endsWith("true\tfalse\tCHECK_DIRECTION"));
        assertTrue(rows.get(3).endsWith("true\tfalse\tCHECK_DIRECTION"));
        assertTrue(rows.get(4).endsWith("false\ttrue\tNOT_REPLICATED"));
        assertFalse(Files.exists(d.resolve("scores.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={"a\t0","a\t-2","a\tNA","a\t1.3","a\t9223372036854775808",
            "a\t2\ng\ta\t2","a\t2\ng\tb\t2","b\t1"})
    void invalidWeightsOrMismatchedRosterRejectTheEntireAnalysis(String row) throws Exception {
        run(2,"winners",WIN+"g\ta\tH4\n","--weights",W+"g\t"+row+"\n");
    }

    @ParameterizedTest
    @ValueSource(strings={"0\t0\t0\t.5\t.5","0\t.3\t.1\tNA\t.6","0\t.3\t.1\t0\t.7",
            "0\t0\t0\t-1\t2","0\t0\t0\t0\t1e-9999999",".1\t.9"})
    void malformedOrAmbiguousPosteriorsFail(String p) throws Exception {
        run(2,"posterior",POST+"g\ta\t"+p+"\n","--weights",W+"g\ta\t1\n");
    }

    @Test void duplicateWinnerIsNotAnotherPeptide() throws Exception {
        run(2,"winners",WIN+"g\ta\tH4\ng\ta\tH3\n","--weights",W+"g\ta\t1\n");
    }

    @Test void groupsMustMatch() throws Exception {
        run(2,"winners",WIN+"g\ta\tH3\n","--weights",W+"x\ta\t1\n");
    }

    @Test void incompleteRosterFailsEvenWithOneCompleteGroup() throws Exception {
        run(2,"winners",WIN+"g\ta\tH4\nx\tb\tH0\n","--weights",W+"g\ta\t1\n");
    }

    @Test void multipleSignalModelIsNotAnAbfCall() throws Exception {
        run(2,"signals",SIG+"g\tp\t1\t1\t3\t0\t0\t0\t0\t1\tInf\t1\tPASS\n",
                "--weights",W+"g\tp\t1\n");
    }

    @Test void missingRosterSkips() throws Exception {
        run(3,"winners",WIN+"g\ta\tH4\n","--weights",null);
    }

    @Test void missingOriginalWorkbookSkips() throws Exception {
        run(3,"p097",null,null,null);
    }

    @Test void workbookMustMatchTheOriginalRelease() throws Exception {
        run(2,"p097","not the original",null,null);
    }

    @Test void requireADenominator() throws Exception {
        run(2,"winners",WIN+"g\ta\tH4\n",null,null);
    }
}
