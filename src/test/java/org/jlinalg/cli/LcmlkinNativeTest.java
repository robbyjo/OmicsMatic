/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LcmlkinNativeTest {
    @TempDir Path dir;
    private static final String HEADER="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    private String[] run(String rows,String out,int expected,String... opts) throws Exception {
        Path file=dir.resolve("input.vcf"),dest=dir.resolve(out);
        Files.writeString(file,HEADER+rows);
        List<String> args=new ArrayList<>(List.of("estimate","--vcf",file.toString(),"--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        try(var ps=new PrintStream(log)){
            assertEquals(expected,LcmlkinNative.run(args.toArray(String[]::new),ps,ps),log.toString());
        }
        return expected==0?Files.readAllLines(dest.resolve("pairs.tsv")).get(1).split("\t"):new String[0];
    }
    @Test void emissionProbabilitiesMatchEnumerationOfSharedFounderAlleles() {
        double[] a={0.1,0.8,0.4},b={0.3,0.9,0.01};
        double[] out=new double[3],ref=new double[3];double p=0.37;
        for(int ibd=0;ibd<=2;ibd++){
            int copies=4-ibd;
            for(int code=0;code<(1<<copies);code++){
                int[] alleles=new int[4];double frequency=1;
                for(int j=0;j<copies;j++){alleles[j]=(code>>j)&1;frequency*=alleles[j]==0?p:1-p;}
                int first=alleles[0]+alleles[1];
                int second=ibd==2?first:(ibd==1?alleles[0]+alleles[2]:alleles[2]+alleles[3]);
                ref[ibd]+=frequency*a[first]*b[second];
            }
        }
        LcmlkinModel.emissions(p,a,0,b,0,out);
        assertArrayEquals(ref,out,1e-14);
    }
    @Test void constrainsInteriorEdgesAndVerticesAtTheirGlobalOptima() {
        var interior=new LcmlkinModel.Data(10);
        for(int i=0;i<10;i++)interior.add(i<2?new double[]{1,0,0}:i<5?new double[]{0,1,0}:new double[]{0,0,1});
        assertEquals("interior",interior.fit().status());assertArrayEquals(new double[]{.2,.3,.5},interior.fit().coefficients(),1e-9);
        var edge=new LcmlkinModel.Data(2);edge.add(new double[]{1,0,0.1});edge.add(new double[]{0,1,0.1});
        assertEquals("edge",edge.fit().status());assertArrayEquals(new double[]{.5,.5,0},edge.fit().coefficients(),1e-9);
        var vertex=new LcmlkinModel.Data(1);vertex.add(new double[]{.9,.2,1});
        assertEquals("vertex",vertex.fit().status());assertArrayEquals(new double[]{0,0,1},vertex.fit().coefficients(),0);
    }
    @Test void returnsUndefinedForZeroInformationAndNonUniqueRidges() {
        var flat=new LcmlkinModel.Data(2);
        assertEquals("no-usable-sites",flat.fit().status());flat.add(new double[]{0,0,0});
        assertEquals("no-usable-sites",flat.fit().status());flat.add(new double[]{2,2,2});
        assertEquals("no-information",flat.fit().status());assertNull(flat.fit().coefficients());
        var ridge=new LcmlkinModel.Data(2);ridge.add(new double[]{1,1,0});
        assertEquals("non-identifiable",ridge.fit().status());
        ridge.add(new double[]{0,0,1});assertNull(ridge.fit().coefficients());
    }
    @Test void equivalentScalesPreserveOrderedRequestedPairAndFullPanelFrequency() throws Exception {
        Path pairs=dir.resolve("pairs.tsv");Files.writeString(pairs,"Ind1\tInd2\nB\tA\n");
        String prefix="1\t42\trs1\tC\tT\t.\tLowQual\tAF=0.9\tGT:";
        String[] raw=run(prefix+"GL\t0/0:1,0.1,0.01\t1/1:0.01,0.1,1\t1/1:0.1,1,0.01\n","r",0,"--pairs",pairs.toString());
        String[] log=run(prefix+"GL\t0|0:-400,-401,-402\t1|1:-402,-401,-400\t1/1:-401,-400,-402\n","l",0,"--pairs",pairs.toString(),"--likelihood-scale","log");
        String[] phred=run(prefix+"PL\t0/0:0,10,20\t1/1:20,10,0\t1/1:10,0,20\n","p",0,"--pairs",pairs.toString(),"--likelihood-scale","phred");
        assertArrayEquals(raw,log);assertArrayEquals(raw,phred);assertEquals("B",raw[0]);assertEquals("A",raw[1]);assertEquals("1",raw[6]);
        String[] site=Files.readAllLines(dir.resolve("r/sites.tsv")).get(1).split("\t");
        assertEquals("3",site[5]);assertEquals((float)1/3,Double.parseDouble(site[6]),0);
    }
    @Test void missingTriplesAndFixedSitesHaveExplicitDenominators() throws Exception {
        String v="chr1\t1\t.\tA\tG\t.\t.\t.\tGT:GL\t";
        String[] row=run(v+"0/0:0,0,0\t1/1:0,0,0\t0/1:0,0,0\n"+v+"0/0:.\t0/1:1,1,1\t0/1:1,1,1\n"+
                          v+"0/0:1,1,1\t0/0:1,1,1\t0/0:1,1,1\n"+v+"./.:.\t.|.:.\t.:.\n"+v.replace("GT:GL","GT")+"0/0\t0/1\t1/1\n","miss",0);
        assertEquals("1",row[6]);assertEquals("0",row[8]);assertEquals("no-usable-sites",row[10]);assertEquals("NA",row[2]);
        String sites=Files.readString(dir.resolve("miss/sites.tsv"));assertTrue(sites.contains("\tfixed"));assertTrue(sites.contains("\tall-GT-missing"));
        assertTrue(sites.contains("\tNA\tNA\tmissing-FORMAT"));
    }
    @Test void explicitlyCountsBestGenotypeTiesAndRejectsPartialPloidy() throws Exception {
        String prefix="1\t1\t.\tA\tC\t.\tPASS\t.\tGT:GL\t";
        String[] best=run(prefix+"0/0:1,1,1\t0/1:1,1,1\t1/1:1,1,1\n","best",0,"--genotype","best");
        assertEquals("1.0",best[2]);assertTrue(Files.readString(dir.resolve("best/WARNINGS.md")).contains("tied maximum"));
        String[] full=run(prefix+"0/0:1,1,1\t0/1:1,1,1\t1/1:1,1,1\n","all",0);
        assertEquals("no-information",full[10]);
        run(prefix+"0/.:1,1,1\t0/1:1,1,1\t1/1:1,1,1\n","partial",2);
        run(prefix+"0/0:1,1\t0/1:1,1,1\t1/1:1,1,1\n","wrong",2);
    }
}
