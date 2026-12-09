/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.random.MersenneTwister;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PedSimNativeTest {
    @TempDir Path root;
    private Path file(String name,String rows) throws IOException {
        return Files.writeString(root.resolve(name),rows);
    }
    private Path output(String name) {return root.resolve(name);}
    private int run(String... args) {
        try(var out=new PrintStream(OutputStream.nullOutputStream())) {return PedSimCli.run(args,out,out);}
    }
    private static PedSimDrop.Tract tract(int end,int founder) {return new PedSimDrop.Tract(end,founder);}

    @Test void crossoversUseInclusiveCoordinatesAndCancelInPairs() {
        var parent=new PedSimDrop.Diploid(List.of(tract(15,0),tract(20,1)),List.of(tract(20,2)));
        assertEquals(List.of(tract(12,0),tract(18,2),tract(20,1)),PedSimDrop.transmit(parent,10,20,0,List.of(12,18)));
        assertEquals(parent.first(),PedSimDrop.transmit(parent,10,20,0,List.of(12,12)));
    }

    @Test void oneToOneIbdSharingHandlesSwitchesAndAutozygousHomologues() {
        var a=new PedSimDrop.Diploid(List.of(tract(20,0)),List.of(tract(14,1),tract(20,0)));
        var b=new PedSimDrop.Diploid(List.of(tract(20,0)),List.of(tract(12,2),tract(15,1),tract(20,0)));
        assertEquals(List.of(new PedSimDrop.State(10,12,1),new PedSimDrop.State(13,14,2),
            new PedSimDrop.State(15,15,1),new PedSimDrop.State(16,20,2)),PedSimDrop.shared(a,b,10,20));
    }

    @Test void sexSpecificMapOffsetsPlateauAndHeader() throws Exception {
        Path map=file("map","1 10 4 6\n1 110 4 26\n1 210 24 46\n");
        Path interference=file("int","#chr nu_M p_M nu_F p_F\n1 3 0.1 4 0.2\n");
        var m=PedSimMap.read(map,interference,new MersenneTwister(123)).get(0);
        assertEquals(110,m.breakpoint(0,4));assertEquals(160,m.breakpoint(0,14));
        assertEquals(10,m.reportCm(60));assertEquals(35,m.reportCm(210));
    }

    @Test void stationaryRenewalMaintainsMeanAndSuppressesShortIntervals() throws Exception {
        Path map=file("map","1 1 0 0\n1 10000001 200 200\n");
        var poissonRng=new MersenneTwister(123);var gammaRng=new MersenneTwister(126);
        var poisson=PedSimMap.read(map,null,poissonRng).get(0);
        var gamma=PedSimMap.read(map,file("int","1 8 0 8 0\n"),gammaRng).get(0);
        int[] events=new int[2],close=new int[2];
        for(int i=0;i<10000;i++) {
            var draws=List.of(poisson.breaks(0,poissonRng),gamma.breaks(0,gammaRng));
            for(int k=0;k<2;k++) {
                var points=draws.get(k);events[k]+=points.size();
                for(int j=1;j<points.size();j++) if(points.get(j)-points.get(j-1)<500000) close[k]++;
            }
        }
        for(int count:events) assertEquals(2,count/10000.0,0.06);
        assertTrue(close[0]>1000 && close[1]<0.1*close[0],Arrays.toString(close));
    }

    @Test void selectedPairsIncludeZerosAndReproduceAcrossRuns() throws Exception {
        String fam=file("fam","id\tfather\tmother\nkid\tdad\tmom\ndad\t0\t0\nsib\tdad\tmom\nmom\t0\t0\n").toString();
        String pairs=file("pairs","id1\tid2\ndad\tkid\ndad\tmom\nkid\tsib\n").toString();
        String map=file("map","1 11 0\n1 10000011 200\n").toString();
        for(String name:List.of("first","second","third")) {
            assertEquals(0,run("simulate","--pedigree",fam,"--pairs",pairs,"--map",map,"--poisson",
                        "--seed",name.equals("third") ? "98" : "99","--replicates","10","--out",output(name).toString()));
        }
        var rows=Files.readAllLines(output("first/pair-summary.tsv"));
        assertEquals(31,rows.size());assertTrue(rows.contains("1\tdad\tkid\t1\t0\t200.0\t0.0\t200.0"));
        assertTrue(rows.contains("1\tdad\tmom\t0\t0\t0.0\t0.0\t0.0"));
        assertEquals(-1,Files.mismatch(output("first/truth.tsv"),output("second/truth.tsv")));
        assertNotEquals(-1,Files.mismatch(output("first/truth.tsv"),output("third/truth.tsv")));
        assertThrows(IllegalArgumentException.class,()->PedSimDrop.family(file("cycle","id\tfather\tmother\na\tb\t0\nb\ta\t0\n")));
    }

    @Test void historicalMarkerFilteringPreservesUnclippedLengthAndMergesOnlyOnRequest() throws Exception {
        StringBuilder grid=new StringBuilder("chromosome\tmorgan\n");
        for(int i=0;i<=5000;i++) grid.append("1\t").append(i/25000.0).append('\n');
        var markers=file("markers",grid.toString());
        var seg=file("raw","A B 1 1 10 IBD1 0 8 8\nA B 1 11 20 IBD2 8 16 8\n"
            +"C D 1 21 30 IBD1 -1 14 15\nE F 1 10 20 IBD1 0 6 6\nX Y 1 1 7 IBD1 -8 -1 7\n");
        for(boolean merge:List.of(false,true)) {
            String name=merge ? "joined" : "separate";
            var args=new ArrayList<>(List.of("summarize","--segments",seg.toString(),"--format","original",
                "--markers",markers.toString(),"--out",output(name).toString()));
            if(merge)args.add("--merge-adjacent");
            assertEquals(0,run(args.toArray(String[]::new)));
            List<String> rows=Files.readAllLines(output(name+"/summary.tsv"));
            assertEquals(4,rows.size());String[] ab=rows.get(1).split("\t");
            assertEquals(merge ? 16.0 : 0.0,Double.parseDouble(ab[3]));
            assertEquals(merge ? "1" : "0",ab[7]);assertEquals("0",ab[9]);
            assertTrue(rows.get(2).startsWith("1\tC\tD\t15.0\t15.0\t1\t15.0\t1\t"));
            assertTrue(rows.get(3).startsWith("1\tE\tF\t0.0\t0.0\t0\t"));
        }
    }

    @Test void strictDensityAndExplicitPairUniverse() throws Exception {
        StringBuilder grid=new StringBuilder();
        for(int i=0;i<=1100;i++) grid.append("s").append(i).append(" 1 ").append(i/22000.0).append(" ").append(i+1).append(" A G\n");
        Path markers=file("markers",grid.toString()),seg=file("raw","A B 1 1 1101 IBD1 0 5 5\n");
        Path pairs=file("pairs","replicate\tid1\tid2\n1\tA\tB\n1\tC\tD\n");
        assertEquals(0,run("summarize","--segments",seg.toString(),"--format","original","--markers",markers.toString(),"--universe",pairs.toString(),"--out",output("density").toString()));
        assertEquals(3,Files.readAllLines(output("density/summary.tsv")).size());
        assertTrue(Files.readString(output("density/WARNINGS.md")).contains("No segment passed"));
    }
}
