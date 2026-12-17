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
import static org.junit.jupiter.api.Assertions.*;

class LoFreqCliTest {
    @TempDir Path temp;
    private static final String T="evidence_id observed probabilities multiplicities local_tests family_tests\n";
    private static final String P="sample_id event_id status fraction ref_fwd ref_rev alt_fwd alt_rev panel_ref panel_alt fp_fwd fp_rev\n";

    private void checkRun(String mode, String input, int expected) throws IOException {
        Path src=temp.resolve("input.tsv.gz"), dst=temp.resolve("result");
        if (input!=null) {
            try(var zipped=new GZIPOutputStream(Files.newOutputStream(src))) {
                zipped.write(input.replace(' ','\t').getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        var msg=new ByteArrayOutputStream();
        try(var stream=new PrintStream(msg)) {
            int actual=LoFreqCli.run(new String[]{mode,"--input",src.toString(),"--out",dst.toString()},stream,stream);
            assertEquals(expected,actual,msg.toString());
        }
        assertEquals(expected==0,Files.exists(dst.resolve("summary.tsv")));
        if (expected!=0) {
            String code=expected==2 ? "FAIL2":"SKIP3";
            assertTrue(msg.toString().contains(code));
            assertTrue(read("WARNINGS.md").contains(code));
            assertFalse(Files.exists(dst.resolve("tails.tsv")));
            assertFalse(Files.exists(dst.resolve("panel.tsv")));
        }
    }
    private String read(String name) throws IOException {
        return Files.readString(temp.resolve("result").resolve(name));
    }
    private String[] row(String file,int i) throws IOException {
        return read(file+".tsv").lines().toList().get(i).split("\t");
    }

    @Test void handEnumerationAndPruning() throws Exception {
        checkRun("tail",T+"a 1 0.1,0.2,0.3 1,1,1 1 1\nb 2 0.1,0.2,0.3 1,1,1 1 1\n",0);
        var a=row("tails",1);
        assertEquals("2",a[3]);
        assertEquals(.28,Double.parseDouble(a[4]),1e-14);
        assertEquals(.496,Double.parseDouble(a[6]),1e-14);
        assertEquals(.098,Double.parseDouble(row("tails",2)[6]),1e-14);
        assertTrue(read("WARNINGS.md").contains("lower bound"));
    }
    @Test void noSourceTestForZeroCount() throws Exception {
        checkRun("tail",T+"u 0 0.2 12 0 0\n",0);
        assertArrayEquals(new String[]{"u","12","0","0","NA","NA","NA","NA","NA","NA","NA","0"},row("tails",1));
        assertTrue(read("WARNINGS.md").contains("no source test"));
    }
    @Test void countEqualsTotal() throws Exception {
        checkRun("tail",T+"a 4 0.5 4 1 4\n",0);
        var r=row("tails",1);
        assertEquals("4",r[3]);
        assertEquals(.0625,Double.parseDouble(r[6]),1e-14);
        assertEquals("12",r[8]);
        assertEquals("26",r[9]);
    }
    @Test void conversionTruncatesButParallelThresholdRounds() throws Exception {
        checkRun("tail",T+"a 1 0.00325 1 1 3\nb 1 0.00336 1 1 3\nc 1 0.00325 1 1 6\n",0);
        assertArrayEquals(new String[]{"1","24","25","0","0"},Arrays.copyOfRange(row("tails",2),7,12));
        assertArrayEquals(new String[]{"1","24","28","0","0"},Arrays.copyOfRange(row("tails",3),7,12));
    }
    @Test void earlyAndFullStatisticsDiffer() throws Exception {
        checkRun("tail",T+"a 2 0.5 10 1 200\n",0);
        assertEquals("3",row("tails",1)[3]);
        assertEquals(.5,Double.parseDouble(row("tails",1)[4]),1e-14);
        assertEquals(1-11./1024,Double.parseDouble(row("tails",1)[6]),1e-14);
    }
    @Test void endpointsUseSourceEpsilon() throws Exception {
        checkRun("tail",T+"a 1 0 1 1 1\nb 1 1 1 1 1\n",0);
        assertEquals(Math.ulp(1.0),Double.parseDouble(row("tails",1)[6]),1e-29);
        assertEquals(1,Double.parseDouble(row("tails",2)[6]));
        assertTrue(read("WARNINGS.md").contains("epsilon"));
    }
    @Test void underflowKeepsLogValue() throws Exception {
        checkRun("tail",T+"z 110 0.0007 110 1 10\n",0);
        assertEquals("NA",row("tails",1)[6]);
        assertEquals(110*Math.log(.0007),Double.parseDouble(row("tails",1)[5]),5e-12);
        assertTrue(read("WARNINGS.md").contains("underflow"));
    }
    @Test void singleSampleFieldsAndTwoSidedTest() throws Exception {
        checkRun("panel",P+"sample e FILTERED 0.4 4 7 2 1 1 9 4 2\nsample f PASS 0.8 0 1 5 4 11 3 4 2\n",0);
        assertEquals("control-not-lower",row("panel",1)[8]);
        var q=row("panel",2);
        assertArrayEquals(new String[]{"PASS","0.8","1","9","4","2","fisher-two-sided"},Arrays.copyOfRange(q,2,9));
        assertEquals(.0027594561852200836,Double.parseDouble(q[9]),1e-14);
        assertEquals((double)(float).0027594561852200836,Double.parseDouble(q[10]));
        assertTrue(read("WARNINGS.md").contains("directional"));
    }
    @Test void arCHExceptions() throws Exception {
        checkRun("panel",P+"s i PASS 0.1 0 0 0 0 1 2 0 0\ns j PASS 0.2 2 2 1 1 0 0 1 1\n"
                +"s k PASS 0.2 1 1 1 1 99 0 1 1\ns l PASS 1 0 0 2 2 0 2 2 2\ns m PASS .5 4 4 4 4 5 5 4 4\n",0);
        assertEquals("zero-depth",row("panel",1)[8]);
        assertEquals("zero-depth",row("panel",2)[8]);
        assertEquals("zero-control-support",row("panel",3)[8]);
        assertEquals("all-support",row("panel",4)[8]);
        assertEquals("control-not-lower",row("panel",5)[8]);
        for(int i=1;i<=5;i++) assertEquals(i<=3 ? "0.0":"1.0",row("panel",i)[9]);
    }
    @Test void panelFlag() throws Exception {
        checkRun("panel",P+"s i PASS .2 2 1 10 10 20 2 10 10\n",0);
        assertEquals("1",row("panel",1)[11]);
    }
    @ParameterizedTest @ValueSource(strings={"tail","panel"})
    void absentInput(String mode) throws Exception { checkRun(mode,null,3); }
    @ParameterizedTest @ValueSource(strings={"", "a -1 .3 5 1 1","a 6 0.3 5 1 1","a 2 0.3 0 1 1",
            "a 2 .1 2 2 1","a 2 .1,.2 2 1 1","a 1 0.1 2 0 4","a 1 NA 3 1 1","a 3 1.1 3 1 1",
            "a 1 -.2 2 1 1","a 1 NaN 1 1 1","a 1 .2 1 1 1\na 1 .2 1 1 1"})
    void badTail(String row) throws Exception { checkRun("tail",T+row+"\n",2); }
    @ParameterizedTest @ValueSource(strings={"s i NA 1 0 0 0 1 2 2 0 1","s i PASS .3 -1 1 1 1 1 1 1 0",
            "s i PASS NaN 0 0 1 1 1 1 1 1","s i PASS .3 1 1 1 1 NA 1 1 1",
            "s i PASS 0 0 0 1 1 1 1 1 1\ns i PASS 1 0 0 1 1 1 1 1 1"})
    void badPanel(String row) throws Exception { checkRun("panel",P+row+"\n",2); }
}
