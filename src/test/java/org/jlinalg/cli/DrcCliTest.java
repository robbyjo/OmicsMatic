/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class DrcCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "feature\tresponse\tdose\tvalue\n";
    private static final String VALID = HEADER
            + "a\tpsi\t10\t0\nb\tlog2cpm\t3\t-2\n"
            + "a\tpsi\t20\t1\na\tpsi\t20\t0.5\na\tpsi\t30\t0.5\na\tpsi\t40\t0.75\n";
    private static final String RESULT = "1\t5\tfitted\t\t-1\t0.1\t0.1\t0.05\t0.9\t0.04\t2\t0.07"
            + "\t0.1\t0.03\t0.4\t0.04\t1.1\t0.04\n";
    private static final String REJECT = "2\t1\trejected\tinsufficient measurements\n";
    private static final String MISSING = "unavailable";

    private void cli(String data, int expected, String message, String... extra) throws Exception {
        Path input = tmp.resolve("input"), destination = tmp.resolve("output");
        if (data != null) Files.writeString(input,data);
        var args = new ArrayList<>(List.of("fit","--input",input.toString(),
                "--rscript",tmp.resolve(MISSING).toString(),"--out",destination.toString()));
        args.addAll(List.of(extra));
        var stream = new ByteArrayOutputStream();
        int code = DrcCli.run(args.toArray(String[]::new), System.out, new PrintStream(stream));
        assertEquals(expected, code, stream.toString());
        assertTrue(stream.toString().contains(message), stream.toString());
        assertTrue(stream.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.exists(destination.resolve("WARNINGS.md")));
        assertFalse(Files.exists(destination.resolve("provider")));
        assertFalse(Files.exists(destination.resolve("predictions.tsv")));
    }

    private List<DrcCli.Curve> curves() throws Exception {
        return DrcCli.prepare(Files.writeString(tmp.resolve("input"), VALID),tmp);
    }

    private void malformed(String contents, String message) throws Exception {
        var series = curves();
        Path p = Files.writeString(tmp.resolve("raw"),contents);
        IOException ex = assertThrows(IOException.class, () -> DrcCli.publish(series,p,tmp,new ArrayList<>()));
        assertTrue(ex.getMessage().contains(message),ex.getMessage());
    }

    @Test void missingProvider() throws Exception { cli(VALID,3,MISSING); }
    @Test void missingInput() throws Exception { cli(null,3,"input"); }
    @Test void unknownVersion() throws Exception { cli(VALID,2,"provider-version","--provider-version","2"); }
    @Test void negativeDose() throws Exception { cli(HEADER+"x\tpsi\t-2\t0.1\n",2,"nonnegative"); }
    @Test void unknownResponse() throws Exception { cli(HEADER+"x\tcounts\t0\t20\n",2,"log2cpm or psi"); }
    @Test void missingValue() throws Exception { cli(HEADER+"x\tpsi\t100\tNA\n",2,"finite"); }
    @Test void invalidFraction() throws Exception { cli(HEADER+"x\tpsi\t100\t40\n",2,"fraction"); }
    @Test void negativeTimeout() throws Exception { cli(VALID,2,"timeout","--timeout","-1"); }
    @Test void noRows() throws Exception { cli(HEADER,2,"measurement"); }

    @Test void interleavedReplicatesAndSeparateNumericIds() throws Exception {
        var groups = curves();
        assertEquals(2,groups.size());
        assertEquals(5,groups.get(0).observations);
        assertEquals(4,groups.get(0).doses.size());
        assertEquals("b",groups.get(1).key.feature());
        var raw = Files.readAllLines(tmp.resolve("data.tsv"));
        assertEquals("1\t1\t10.0\t0.0",raw.get(1));
        assertEquals("2\t0\t3.0\t-2.0",raw.get(2));
    }

    @Test void completeCurveAndExplicitRejection() throws Exception {
        var warnings = new ArrayList<String>();
        var groups = curves();
        int count = DrcCli.publish(groups, Files.writeString(tmp.resolve("fits"),RESULT+REJECT), tmp, warnings);
        assertEquals(1,count);
        assertEquals(2,warnings.size());
        assertEquals(5, Files.readAllLines(tmp.resolve("coefficients.tsv")).size());
        var pred = Files.readAllLines(tmp.resolve("predictions.tsv"));
        assertEquals(4,pred.size());
        assertTrue(pred.get(3).endsWith("3160\t1.1\t0.04\ttrue"));
        var outcomes = Files.readString(tmp.resolve("curves.tsv"));
        assertTrue(outcomes.contains("PSI prediction outside [0,1]"));
        assertTrue(outcomes.contains("Extrapolation at 0"));
        assertTrue(outcomes.contains("insufficient measurements"));
    }

    @Test void incompleteOutput() throws Exception { malformed(RESULT,"Incomplete"); }
    @Test void extraOutput() throws Exception { malformed(RESULT+REJECT+REJECT,"Extra"); }
    @Test void reorderedIds() throws Exception { malformed(REJECT+RESULT,"Mismatched"); }
    @Test void negativeSE() throws Exception { malformed(RESULT.replace("0.03","-0.03")+REJECT,"Negative"); }
    @Test void nonfiniteEstimate() throws Exception { malformed(RESULT.replace("0.4\t","NaN\t")+REJECT,"finite"); }
    @Test void truncatedReport() throws Exception { malformed("1\t5\tfitted\t\t1\n"+REJECT,"incomplete"); }
    @Test void allRejected() throws Exception {
        malformed("1\t5\trejected\tno fit\n"+REJECT,"No usable");
    }
}
