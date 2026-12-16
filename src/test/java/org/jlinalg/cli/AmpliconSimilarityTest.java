/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class AmpliconSimilarityTest {
    @TempDir Path dir;
    private int run(String a,String b,String... opts)throws Exception{
        Files.writeString(dir.resolve("a.txt"),a);Files.writeString(dir.resolve("b.txt"),b);
        Path roster=dir.resolve("graphs.tsv");Files.writeString(roster,"amplicon\tgraph\nfirst\ta.txt\nlater\tb.txt\n");
        var args=new ArrayList<>(List.of("--graphs",roster.toString(),"--out",dir.resolve("out").toString()));
        args.addAll(List.of(opts));return AmpliconSimilarity.run(args.toArray(String[]::new),System.out,System.err);
    }
    private String[] data(String filename)throws Exception{return Files.readAllLines(dir.resolve("out").resolve(filename)).get(1).split("\t");}
    private static String segment(int a,int b,double cn){return "sequence chr1:"+a+"- chr1:"+b+"+ "+cn+"\n";}
    private static String edge(int a,int b){return "discordant chr1:"+a+"+->chr1:"+b+"- 1\n";}
    @Test void inclusiveBasesDirectionalMatchesAndDuplicateRows()throws Exception{
        String seq=segment(10,10009,5);
        String a=seq+seq+edge(100,2600);
        String b=segment(10,5009,8)+edge(110,2610)+edge(110,2610);
        assertEquals(0,run(a,b,"--no-lc-filter","true"));
        var x=data("similarity.tsv");assertEquals("later",x[0]);assertEquals("first",x[1]);
        assertEquals(.9375,Double.parseDouble(x[2]));assertEquals(.5,Double.parseDouble(x[11]));
        assertEquals(2.,Double.parseDouble(x[12]));assertEquals("2",x[13]);assertEquals("5000",x[16]);
        assertEquals("10000",x[18]);assertEquals(100.0,AmpliconSimilarity.percentile(1,new double[]{.1,1,1}));
        assertEquals(75.0,AmpliconSimilarity.percentile(.5,new double[]{.1,.5,.5,.6}));
    }
    @Test void strictBreakDistanceAndEndpointOrder()throws Exception{
        String a=segment(0,10000,7)+edge(100,3000);
        String b=segment(0,10000,7)+"discordant chr1:3100+->chr1:250- 9\n";
        assertEquals(0,run(a,b,"--no-lc-filter","true"));
        var x=data("similarity.tsv");assertEquals("0",x[13]);assertEquals(.25,Double.parseDouble(x[2]));
    }
    @Test void maskLengthAndGraphOrderMatter()throws Exception{
        Path lc=dir.resolve("lc.bed"),cg=dir.resolve("cg.bed");
        Files.writeString(lc,"chr1\t100\t7600\nchr1\t20000\t27501\n");Files.writeString(cg,"chr1\t10000\t10001\n");
        String eligible=segment(100,9999,5);String masked=segment(10000,11000,8)+segment(26000,28000,9);
        String a=eligible+masked+segment(30000,30500,4.5)+edge(10000,13000)+edge(9999,12499);
        String b=edge(9999,12499)+eligible+edge(100,2599);
        assertEquals(0,run(a,b,"--low-complexity",lc.toString(),"--conserved",cg.toString()));
        assertEquals("NO_ELIGIBLE_BREAKPOINT",data("pairs.tsv")[2]);
        var g=data("graphs.tsv");assertEquals("1",g[3]);assertEquals("9900",g[4]);assertEquals("1",g[6]);
        assertEquals(1,Files.readAllLines(dir.resolve("out/similarity.tsv")).size());
    }
    @Test void absentFiltersRequireExplicitChoice()throws Exception{
        assertEquals(2,run(segment(1,2,6),segment(1,2,6)));
    }
    @Test void rejectsMalformedCoordinates()throws Exception{
        assertEquals(2,run("sequence chr1:500+ chr1:12- 9\n",segment(1,2,6),"--no-lc-filter","true"));
    }
}
