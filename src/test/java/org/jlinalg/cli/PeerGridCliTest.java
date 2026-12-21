/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PeerGridCliTest {
    @TempDir Path dir;
    static final String COUNTS = "group\tfactors\tdiscoveries\n";
    static final String TESTS = "factors\tgene_id\tvariant_id\tp\n";

    String data(String s) throws IOException {
        return Files.writeString(dir.resolve(UUID.randomUUID()+".tsv"),s).toString();
    }

    Path run(int expected, String... options) throws IOException {
        Path dest = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("select","--out",dest.toString()));
        args.addAll(List.of(options));
        var trace = new ByteArrayOutputStream();
        var stream = new PrintStream(trace);
        assertEquals(expected,PeerWorkflowCli.run(args.toArray(String[]::new),stream,stream),trace::toString);
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(dest)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    @ParameterizedTest @CsvSource({"149,15","150,30","249,30","250,45","349,45","350,60"})
    void sizeBands(int n,int expected) throws Exception {
        Path d = run(0,"--profile","p183","--samples",String.valueOf(n));
        assertTrue(Files.readString(d.resolve("selection.tsv")).contains(n+"\t"+expected+"\tSAMPLE_BAND"));
    }

    @Test void nearestIsNotFirstExceedance() throws Exception {
        String rows = COUNTS + "a\t5\t94\na\t20\t98\na\t50\t100\nb\t5\t90\nb\t20\t100\nb\t50\t100\n";
        Path d = run(0,"--profile","p019","--grid","5,20,50","--counts",data(rows));
        String text = Files.readString(d.resolve("selection.tsv"));
        assertTrue(text.contains("100\t5\tCLOSEST_TO_95_PERCENT"));
        assertTrue(text.contains("100\tNA\tTIED"));
    }

    @Test void nextGainStrictAndZeroBaseline() throws Exception {
        StringBuilder rows = new StringBuilder(COUNTS);
        int[] y = {0,0,100,101,102,110,190,199,199,205,200};
        for (int j=0; j<=10; j++) {
            rows.append("A\t"+(10*j)+"\t"+y[j]+"\n");
            rows.append("B\t"+(10*j)+"\t"+(30+j)+"\n");
            rows.append("C\t"+(10*j)+"\t0\n");
        }
        Path d = run(0,"--profile","p212","--counts",data(rows.toString()));
        String result = Files.readString(d.resolve("selection.tsv"));
        assertTrue(result.contains("205\t30\tBEFORE_FIRST_GAIN_LT_1_PERCENT"));
        assertTrue(result.contains("40\tNA\tNO_PLATEAU"));
        assertTrue(result.contains("0\tNA\tNO_DISCOVERIES"));
    }

    @Test void minimumMaximumAndStrictAdjustedGate() throws Exception {
        StringBuilder rows = new StringBuilder(TESTS);
        for (int k=5;k<=50;k+=5)
            rows.append(k+"\tA\tv1\t"+(k==20||k==25 ? "0.049":"0.05")+"\n");
        var d = run(0,"--profile","p203","--tests",data(rows.toString()));
        assertTrue(Files.readString(d.resolve("selection.tsv")).contains("1\t20\tMINIMUM_AT_MAXIMUM\t20,25"));
    }

    @Test void bhWithinSettingAndCountEachGeneOnce() throws Exception {
        String rows = TESTS+"0\tA\ta\t0.01\n0\tA\tb\t0.01\n0\tB\tc\t0.06\n"
                +"1\tA\ta\t0.01\n1\tA\tb\t0.99\n1\tB\tc\t0.03\n";
        var d = run(0,"--profile","max","--tests",data(rows),"--grid","0,1",
                "--alpha","0.05","--unit","genes","--adjust","bh");
        String result = Files.readString(d.resolve("curve.tsv"));
        assertTrue(result.contains("analysis\t0\t1\t"));
        assertTrue(result.contains("analysis\t1\t2\t"));
        assertTrue(Files.readString(d.resolve("tests.tsv")).contains("0.015\tSUPPLIED"));
    }

    @Test void noSelectionForAnUnspecifiedSkinDecision() throws Exception {
        StringBuilder rows = new StringBuilder(COUNTS);
        for (int k : new int[]{0,5,10,20,30,40,50}) rows.append("S\t"+k+"\t"+k+"\n");
        var d = run(0,"--profile","p219","--grid","0,5,10,20,30,40,50","--counts",data(rows.toString()));
        assertTrue(Files.readString(d.resolve("selection.tsv")).contains("50\tNA\tREVIEW_OVERFITTING\t50"));
    }

    @Test void incompleteTestsWithholdChoice() throws Exception {
        String samples = "\ta\tb\tc\td\te\tf\n";
        String expression = data("feature_id"+samples+"g\t3\t4\t8\t3\t4\t6\n");
        String genotypes = data("variant_id"+samples+"v\t0\t0\t0\t0\t0\t0\n");
        String factors = data("sample_id\tF\na\t3\nb\t1\nc\t4\nd\t5\ne\t2\nf\t0\n");
        var d=run(0,"--profile","max","--expression",expression,"--genotypes",genotypes,
                "--pairs",data("gene_id\tvariant_id\ng\tv\n"),"--factors",factors,
                "--grid","0,1","--alpha","0.05","--unit","pairs","--adjust","bh");
        assertTrue(Files.readString(d.resolve("selection.tsv")).contains("UNTESTABLE"));
        assertFalse(Files.exists(d.resolve("selected-covariates.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"duplicate","missing","setting","order","unit","underflow","negative","file"})
    void failedScansDoNotPublishPartialResults(String kind) throws Exception {
        String a = "0\tg\tv\t0.1\n", b = "1\tg\tv\t0.05\n";
        if (kind.equals("file")) {
            run(3,"--profile","p212","--counts",dir.resolve("absent").toString());
            return;
        }
        String text = switch (kind) {
            case "duplicate" -> a+a+b;
            case "missing" -> a;
            case "setting" -> a+"2\tg\tv\t0.05\n";
            case "order" -> a+b.replace("\tv\t","\tw\t");
            case "negative" -> a+b.replace("0.05","-0.05");
            case "underflow" -> a+b.replace("0.05","1e-500");
            default -> a+b;
        };
        run(2,"--profile","max","--tests",data(TESTS+text),"--grid","0,1",
                "--unit",kind.equals("unit") ? "snps" : "pairs","--alpha","0.05","--adjust","none");
    }
}
