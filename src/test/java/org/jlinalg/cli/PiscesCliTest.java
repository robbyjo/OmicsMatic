/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PiscesCliTest {
    private static final String HEAD = "id\tcategory\tsupport\tdepth\tnoise_q\tlabel\tlod\n";
    private static final String ROW = "x\tc12\t5\t100\t20\thet\t0.01\n";
    @TempDir Path dir;

    private static String profile(int top) {
        var body = new StringBuilder("category\tcount\tpossible\n");
        for (int i=1;i<=12;i++) body.append("c").append(i).append('\t')
                .append(i==12 ? top : 5).append("\t1000\n");
        return body.toString();
    }

    private List<String[]> run(String op,String input,String calibration,int status) throws Exception {
        Path src=dir.resolve("input.tsv.gz"),dest=dir.resolve("reports");
        if (input!=null) try (var stream=new GZIPOutputStream(Files.newOutputStream(src))) {
            stream.write(input.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var args=new ArrayList<>(List.of(op,"--input",src.toString(),"--out",dest.toString()));
        if (calibration!=null) {
            var f=dir.resolve("profile.tsv");
            if (!calibration.isEmpty()) Files.writeString(f,calibration);
            args.addAll(List.of("--profile",f.toString()));
        }
        var bytes=new ByteArrayOutputStream();
        try (var logger=new PrintStream(bytes)) {
            assertEquals(status,PiscesCli.run(args.toArray(String[]::new),logger,logger),bytes.toString());
        }
        if (status>0) {
            String marker=status==3 ? "SKIP3":"FAIL2";
            assertTrue(bytes.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(dest.resolve(op+".tsv")));
            assertFalse(Files.exists(dest.resolve("calibration.tsv")));
            return List.of();
        }
        return Files.readAllLines(dest.resolve(op+".tsv")).stream().skip(1).map(s->s.split("\t")).toList();
    }

    @ParameterizedTest @CsvSource({"0,100,0","1,100,2","5,100,24","10,200,43","25,500,98","250,5000,100"})
    void upstreamQualityExamples(int k,int n,int q) { assertEquals(q,PiscesCli.quality(k,n,20)); }

    @Test void bothQualities() throws Exception {
        var row=run("score",HEAD+ROW,null,0).get(0);
        assertArrayEquals(new String[]{"x","c12","5","100","het","20","24","24","0","false",
                "20","24","24","0","false"},row);
    }

    @Test void unchangedAtCutoff() throws Exception {
        var row=run("score",HEAD+ROW,profile(5),0).get(0);
        assertEquals("false",row[9]);
        assertTrue(Files.readString(dir.resolve("reports/WARNINGS.md")).contains("cutoff"));
    }

    @Test void adjustedQualityReplacesGq() throws Exception {
        var row=run("score",HEAD+ROW,profile(70),0).get(0);
        assertArrayEquals(new String[]{"true","10","0","0","0","true"},Arrays.copyOfRange(row,9,15));
        assertTrue(Files.readString(dir.resolve("reports/WARNINGS.md")).contains("below 30"));
    }

    @Test void zeroDepth() throws Exception {
        var row=run("score",HEAD+"x\tc1\t0\t0\t30\thom-ref\t0.01\n",null,0).get(0);
        assertArrayEquals(new String[]{"0","0","0"},Arrays.copyOfRange(row,6,9));
        assertTrue(Files.readString(dir.resolve("reports/WARNINGS.md")).contains("zero-depth"));
    }

    @Test void legacyGammaSwitch() throws Exception {
        var rows=run("score",HEAD+"x\tc1\t9301\t10000\t30\thom-alt\t0.075\n"
                +"y\tc1\t9300\t10000\t30\thom-alt\t0.075\n",null,0);
        assertEquals("15",rows.get(0)[7]);
        assertEquals("43",rows.get(1)[7]);
    }

    @Test void noCall() throws Exception {
        var row=run("score",HEAD+ROW.replace("het","no-call"),null,0).get(0);
        assertEquals("0",row[7]);
        assertEquals("0",row[8]);
    }

    @Test void groupsKeepMultiplicity() throws Exception {
        var rows=run("summarize","cohort\tsample\tfraction\na\ts\t0.5\nb\ts\t1\na\ts\t0.5\na\ts\t0.2\n",null,0);
        assertEquals(2,rows.size());
        assertEquals("3",rows.get(0)[2]);
        assertEquals(.4,Double.parseDouble(rows.get(0)[3]),1e-15);
        assertEquals("1",rows.get(1)[2]);
    }

    @Test void missingInput() throws Exception { run("score",null,null,3); }
    @Test void missingProfile() throws Exception { run("score",HEAD+ROW,"",3); }
    @Test void emptyInput() throws Exception { run("score",HEAD,null,2); }
    @Test void duplicateRow() throws Exception { run("score",HEAD+ROW+ROW,null,2); }
    @Test void duplicateCategory() throws Exception { run("score",HEAD+ROW,profile(5).replace("c12","c1"),2); }
    @Test void impossibleTotal() throws Exception { run("score",HEAD+ROW,profile(1000),2); }
    @Test void inconsistentTotals() throws Exception { run("score",HEAD+ROW,profile(6).replace("6\t1000","6\t900"),2); }
    @Test void missingCategory() throws Exception { run("score",HEAD+ROW,profile(5).replace("c12","z"),2); }
    @Test void incompleteProfile() throws Exception { run("score",HEAD+ROW,profile(5).split("c12")[0],2); }

    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-0.01","0","1.001"})
    void invalidLod(String s) throws Exception { run("score",HEAD+ROW.replace("0.01",s),null,2); }
    @ParameterizedTest @ValueSource(strings={"NaN","-0.1","1.1"})
    void invalidFraction(String s) throws Exception { run("summarize","cohort\tsample\tfraction\na\tb\t"+s+"\n",null,2); }

    @ParameterizedTest @ValueSource(strings={"-1","101","5.5"})
    void invalidSupport(String s) throws Exception { run("score",HEAD+ROW.replace("5",s),null,2); }
    @Test void invalidLabel() throws Exception { run("score",HEAD+ROW.replace("het","NA"),null,2); }
}
