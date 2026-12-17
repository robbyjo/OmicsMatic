/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.jlinalg.cli.CamelCli.*;
import static org.junit.jupiter.api.Assertions.*;

final class CamelCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private static final String HEADER="sample\tgroup\tfile\n";
    private static final Options PAPER=new Options(5,5,.2,1,1);
    private int call(String... args) {
        var out=new PrintStream(messages);
        return CamelCli.run(args,out,out);
    }
    private int runDmr() {
        return call("dmr","--index",dir.resolve("index.h5").toString(),
                "--samples",dir.resolve("samples.tsv").toString(),"--out",dir.resolve("out").toString());
    }

    @Test void help() {
        assertEquals(0,call("--help"));
        assertTrue(messages.toString().contains("control minus case"));
    }
    @Test void badMode() {
        assertEquals(2,call("call"));
    }
    @Test void unavailable() {
        assertEquals(3,runDmr());
        assertTrue(messages.toString().contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/dmrs.tsv")));
    }
    @Test void bothGroupsRequired() throws Exception {
        Files.writeString(dir.resolve("index.h5"),"index");
        Files.writeString(dir.resolve("a.h5"),"a");
        Files.writeString(dir.resolve("samples.tsv"),HEADER+"x\tcase\ta.h5\n");
        assertEquals(2,runDmr());
        assertTrue(messages.toString().contains("both case and control"));
    }
    @Test void noRepeatedSamples() throws Exception {
        Files.writeString(dir.resolve("index.h5"),"index");
        Files.writeString(dir.resolve("a.h5"),"a");
        Files.writeString(dir.resolve("samples.tsv"),HEADER+"x\tcase\ta.h5\ny\tcontrol\t./a.h5\n");
        assertEquals(2,runDmr());
        assertTrue(messages.toString().contains("already used"));
    }
    @Test void invalidFraction() {
        for (String s:List.of("NaN","-0.1","1.1","e"))
            assertThrows(IOException.class,()->limit(Map.of("x",s),"x","0.1"));
    }
    @Test void strandsAndMask() throws Exception {
        boolean[] mask={false,true,false,false};
        assertArrayEquals(new double[]{.375,.5,1,0},fractions(
                new int[]{1,2,2,3, 0,1,3,2, 4,0,0,0, 0,0,0,0},mask,5));
        assertArrayEquals(new boolean[]{false,true,true,true},mask);
    }
    @Test void wideCounts() throws Exception {
        int max=Integer.MAX_VALUE;
        assertEquals(.5,fractions(new int[]{max,max,max,max},new boolean[1],1)[0]);
    }
    @Test void invalidCounts() {
        assertThrows(IOException.class,()->fractions(new int[]{1,-1,1,1},new boolean[1],1));
        assertThrows(IOException.class,()->fractions(new int[]{1,1},new boolean[1],1));
    }
    @Test void linearQuantiles() {
        double[] a={0,1,5,10};
        assertEquals(6.25,percentile(a,.75));
        assertEquals(.075,percentile(a,.025),1e-12);
        assertEquals(9.625,percentile(a,.975),1e-12);
    }
    @Test void gapsAndTrimmedTerminalSite() throws Exception {
        var spans=runs(new double[]{0,4,2,2,4,0,0,0,3,3,0},2,true,"X");
        assertEquals(List.of(new Run(1,5,2),new Run(8,9,1)),spans);
    }
    @Test void strictThresholdAndLastSingleton() throws Exception {
        assertEquals(List.of(new Run(1,3,2)),
                runs(new double[]{0,-3,-3,-2,-2,-2,-4,0},-2,false,"1"));
    }
    @Test void unsupportedTails() {
        assertThrows(IOException.class,()->runs(new double[]{0,0,0},0,true,"1"));
        assertThrows(IOException.class,()->runs(new double[]{0,2,0},0,true,"1"));
        assertThrows(IOException.class,()->runs(new double[]{0,-1,-1},-1,true,"1"));
    }

    private double[][] contrast() {
        double[][] y=new double[2][500];
        Arrays.fill(y[0],100,108,1);
        Arrays.fill(y[1],20,28,1);
        return y;
    }
    @Test void twoDirectionsAndZeroCap() throws Exception {
        var result=analyze(contrast(),1,new boolean[500],PAPER,"1");
        assertEquals(0,result.cap());
        assertEquals(2,result.calls().size());
        assertEquals(new Run(20,27,7),result.calls().get(0).span());
        assertEquals(1,result.calls().get(0).difference());
        assertEquals(-1,result.calls().get(1).difference());
    }
    @Test void sharedCoverageFailure() throws Exception {
        boolean[] mask=new boolean[500];
        mask[24]=true;
        double[][] y=contrast();
        var result=analyze(y,1,mask,PAPER,"1");
        assertEquals(1,result.masked());
        assertEquals(0,y[1][24]);
        assertEquals(new Run(20,27,6),result.calls().get(0).span());
    }
    @Test void includesFirstPositionBeyondDisplayedSpan() throws Exception {
        double[][] y=contrast();
        y[1][27]=.5;
        var result=analyze(y,1,new boolean[500],PAPER,"1");
        assertEquals((7+.25)/(7+.5),result.calls().get(0).difference(),1e-14);
    }
    @Test void countIsNotSignificantCount() throws Exception {
        boolean[] mask=new boolean[500];
        mask[21]=mask[22]=mask[25]=true;
        var result=analyze(contrast(),1,mask,PAPER,"1");
        assertEquals(1,result.calls().size());
        assertTrue(result.calls().get(0).difference()<0);
    }
    @Test void sampleMeanRange() {
        var values=new double[][]{{1,1,0},{0,0,0},{1,1,1}};
        assertEquals(.5,range(values,new boolean[]{false,true,false},new Run(0,3,2),0,2));
        assertTrue(selected(new Call(new Run(0,3,2),.3,.15,.3),new Options(5,5,.2,.15,.3)));
        assertFalse(selected(new Call(new Run(0,3,2),.3,.16,.3),new Options(5,5,.2,.15,.3)));
    }

    private void sampleData(boolean malformed) throws Exception {
        Files.writeString(dir.resolve("samples.tsv"),HEADER+"x\tcontrol\ta.h5\ny\tcase\tb.h5\n");
        int[] pos=new int[500];
        int[][] a=new int[500][4],b=new int[500][4];
        for (int i=0;i<500;i++) {
            pos[i]=2*i+1;
            a[i][i>=20 && i<28 ? 0 : 1]=5;
            b[i][i>=100 && i<108 ? 2 : 3]=5;
        }
        try (var index=HdfFile.write(dir.resolve("index.h5"));
             var control=HdfFile.write(dir.resolve("a.h5"));
             var cases=HdfFile.write(dir.resolve("b.h5"))) {
            for(int i=1;i<=23;i++){
                String chr=i==23?"X":Integer.toString(i);
                index.putGroup(chr).putDataset("cpg_positions",pos);
                control.putGroup(chr).putDataset("methylation",a);
                cases.putGroup(chr).putDataset("methylation",malformed && i==23 ? new int[4][4] : b);
            }
        }
    }
    @Test void completeHdf5() throws Exception {
        sampleData(false);
        assertEquals(0,runDmr(),messages::toString);
        var calls=Files.readAllLines(dir.resolve("out/dmrs.tsv"));
        assertEquals(47,calls.size());
        assertEquals("1\t41\t54\t7\t1.0",calls.get(1));
        assertEquals("X\t201\t214\t7\t-1.0",calls.get(46));
        assertEquals(calls,Files.readAllLines(dir.resolve("out/selected.tsv")));
    }
    @Test void missingPositionsNeverPublishPartialResults() throws Exception {
        sampleData(true);
        assertEquals(2,runDmr(),messages::toString);
        assertTrue(messages.toString().contains("matching N by 4"));
        assertFalse(Files.exists(dir.resolve("out/dmrs.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("FAIL2"));
    }
}
