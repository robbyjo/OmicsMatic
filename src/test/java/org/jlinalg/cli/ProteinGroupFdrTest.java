/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ProteinGroupFdrTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tScore\tReverse\tOnly identified by site\tPotential contaminant\tQ-value\taccession\n";
    private static final String BODY = "4\t2\t\t\t\t0.25\t\n"
            +"3\t3\t+\t\t\t0.5\tREV\n"
            +"1\t5\t\t\t\t0\t\"target\"\n"
            +"2\t4\t\t\t+\t0\tcontaminant\n"
            +"5\t3.0\t\t\t\t0.33333\tb\n"
            +"6\t-2\t+\t+\t\t1\tc\n";
    private static final String INPUT = HEADER+BODY;

    private Path invoke(String text, int code, String... extra) throws Exception {
        Path f = dir.resolve("groups.tsv.gz");
        if (text != null) try (var gzip = new GZIPOutputStream(Files.newOutputStream(f))) {
            gzip.write(text.getBytes(UTF_8));
        }
        var dest = dir.resolve("out-"+UUID.randomUUID());
        var args = new ArrayList<>(List.of("fdr","--input",f.toString(),"--out",dest.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,ProteinGroupsCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String message = code==2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString().contains(message));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(message));
            assertFalse(Files.exists(dest.resolve("selected.tsv")));
        }
        return dest;
    }

    @Test void retainOriginalRowsAndUseSuffixMinimum() throws Exception {
        Path d = invoke(INPUT,0,"--fdr","0.25");
        var levels = Files.readAllLines(d.resolve("curve.tsv"));
        assertEquals(5, levels.size());
        assertEquals("3.0\t1\t1\t3\t1\t0.3333333333333333\t0.3333333333333333\t0.25\t1\tWITHIN_TIE",levels.get(3));
        assertEquals(HEADER+BODY.lines().filter(s -> "415".contains(s.substring(0,1)))
                .map(s -> s+"\n").reduce("",String::concat),Files.readString(d.resolve("selected.tsv")));
        var groups = Files.readAllLines(d.resolve("groups.tsv"));
        assertEquals("6\t-2.0\t1\t0\t1\t1\tNA\tNA\tNA\tSITE_ONLY\t0",groups.get(6));
        assertTrue(groups.get(2).endsWith("\t0\tWITHIN_TIE\t0"));
        assertTrue(groups.get(5).endsWith("\t1\tWITHIN_TIE\t1"));
    }

    @Test void correctedThresholdStillChecksUncorrectedReportedRatios() throws Exception {
        var d = invoke(INPUT,0,"--fdr","0.25","--plus-one","yes");
        assertEquals(HEADER,Files.readString(d.resolve("selected.tsv")));
        var levels = Files.readAllLines(d.resolve("curve.tsv"));
        assertTrue(levels.get(3).endsWith("\t0.6666666666666666\t0.5\t0\tWITHIN_TIE"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("No forward"));
    }

    @Test void missingClassAndMissingQColumn() throws Exception {
        for (String flag : List.of("+","")) {
            var d = invoke(HEADER.replace("Q-value","unused")+"7\t2\t"+flag+"\t\t\t0\ta\n",0);
            assertTrue(Files.readString(d.resolve("curve.tsv")).endsWith("\tNA\t0\tNO_Q\n"));
            assertEquals(HEADER.replace("Q-value","unused"),Files.readString(d.resolve("selected.tsv")));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("Only one class"));
        }
    }

    @Test void leadingDecoysHaveUndefinedRatioAndCappedQ() throws Exception {
        var d = invoke(HEADER+"a\t4\t+\t\t\t1\ta\nb\t3\t+\t\t\t1\tb\nc\t2\t\t\t\t1\tc\n",0);
        var levels = Files.readAllLines(d.resolve("curve.tsv"));
        assertTrue(levels.get(1).endsWith("\tNA\tNA\t1.0\t0\tUNRESOLVED"));
        assertTrue(levels.get(3).endsWith("\t2.0\t2.0\t1.0\t0\tMISMATCH"));
    }

    @Test void inconsistenciesAreVisible() throws Exception {
        var d = invoke(INPUT.replace("0.33333","0.23").replace("\t-2\t","\t-3\t"),0);
        String w = Files.readString(d.resolve("WARNINGS.md"));
        assertTrue(w.contains("incompatible"));
        assertTrue(w.contains("site-only"));
        assertTrue(Files.readString(d.resolve("curve.tsv")).contains("MISMATCH"));
    }

    @Test void missingFile() throws Exception { invoke(null,3); }

    @ParameterizedTest
    @ValueSource(strings = {"-0.1","1.2","NaN","Infinity","NA"})
    void badCutoff(String v) throws Exception { invoke(INPUT,2,"--fdr",v); }

    @Test void malformedInputOrOption() throws Exception {
        invoke(INPUT,2,"--q-digits","0");
        invoke(INPUT,2,"--plus-one","sometimes");
        invoke(INPUT.replace("Reverse","Score"),2);
        invoke(INPUT.replace("3\t3\t+", "3\t3\t1"),2);
        invoke(INPUT.replace("4\t2", "4\tNaN"),2);
        invoke(INPUT.replace("4\t2", "4\t-1"),2);
        invoke(INPUT.replace("4\t2", "1\t2"),2);
        invoke(INPUT.replace("0.25","1.1"),2);
        invoke(INPUT.replace("0.25",""),2);
        invoke(INPUT+"short\n",2);
        invoke(HEADER,2);
        invoke(HEADER+"1\t-2\t\t+\t\t1\tc\n",2);
    }
}
