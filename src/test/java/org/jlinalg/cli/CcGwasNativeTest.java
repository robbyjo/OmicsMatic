/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CcGwasNativeTest {
    @TempDir Path dir;
    private static final String HEAD="SNP\tCHR\tBP\tEA\tNEA\tFRQ\tOR\tP\tNeff\tSE\n";
    private static final String CONTRAST="pair\tSNP\tA1A0_beta\tB1B0_beta\tOLS_weight_A\tOLS_weight_B\tK_A1A0\tK_B1B0";
    private Path write(String name,String data)throws Exception{Path f=dir.resolve(name);Files.writeString(f,data);return f;}
    private int cmd(String op,String dest,String... flags){
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(dest).toString()));args.addAll(List.of(flags));
        return CcGwasNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private static String line(String id,int bp,String ea,String nea,double n,double f,double odds){
        double z=CcGwasModel.viaOdds(odds,f)*Math.sqrt(n);
        return id+"\t1\t"+bp+"\t"+ea+"\t"+nea+"\t"+f+"\t"+odds+"\t0.2\t"+n+"\t"+(odds==1?.01:Math.log(odds)/z)+"\n";
    }
    private Path parameters()throws Exception{
        return write("p","parameter\tvalue\nK_A1A0\t0.1\nK_B1B0\t0.2\nh2l_A1A0\t0.2\nh2l_B1B0\t0.3\nrg_A1A0_B1B0\t0.5\nm\t10000\n"
                +"intercept_A1A0_B1B0\t0.4\nN_A1\t10000\nN_A0\t10000\nN_B1\t10000\nN_B0\t10000\nN_overlap_A0B0\t2000\n");
    }
    @Test void reproducesAlleleFlipAndQcOrdering()throws Exception{
        String core=line("r1",100,"A","C",120000,.4,1.15);
        String lowDup=line("r1",100,"A","C",79999,.4,1.15);
        String dup=line("d",11,"A","C",120000,.4,1.1)+line("d",12,"A","C",120000,.4,2.5);
        String both=line("r2",101,"A","T",90000,.4,1.15)+line("r3",102,"A","G",120000,.01,1.15);
        Path a=write("A",HEAD+core+lowDup+dup+both), b=write("B",HEAD+line("r1",100,"C","A",80000,.6,1.15)+dup+both);
        assertEquals(0,cmd("analyze","out","--a",a.toString(),"--b",b.toString(),"--parameters",parameters().toString()));
        var results=Files.readAllLines(dir.resolve("out/results.tsv"));
        assertEquals(2,results.size());String[] f=results.get(1).split("\t");
        var header=List.of(results.get(0).split("\t"));
        assertEquals("r1",f[0]);assertTrue(Double.parseDouble(f[header.indexOf("A1A0_beta")])>0);assertTrue(Double.parseDouble(f[header.indexOf("B1B0_beta")])<0);
        assertEquals(1/Math.sqrt(80000),Double.parseDouble(f[header.indexOf("B1B0_se")]),1e-15);
        assertTrue(Files.readString(dir.resolve("out/model.tsv")).contains("error_correlation\t0.1\n"));
    }
    @Test void contrastPreservesEffectScaleAndOptionalUncertainty()throws Exception{
        String h=CONTRAST+"\tA1A0_se\tB1B0_se\terror_correlation\n";
        String data="p\trs\t0.2\t0.3\t1.5\t-0.5\t0.1\t0.2\t";
        Path f=write("effects",h+data+".01\t.02\t0.3\n"+data+"NA\tNA\tNA\n");
        assertEquals(0,cmd("contrast","out","--input",f.toString()));
        var rows=Files.readAllLines(dir.resolve("out/contrasts.tsv"));String[] a=rows.get(1).split("\t");
        assertEquals(.15,Double.parseDouble(a[2]),1e-15);
        assertEquals(Math.sqrt(.015*.015+.01*.01-2*.3*.015*.01),Double.parseDouble(a[3]),1e-15);
        assertEquals(-.06,Double.parseDouble(a[5]),1e-15);
        assertTrue(rows.get(2).endsWith("\tNA\tNA"));assertTrue(Files.exists(dir.resolve("out/WARNINGS.md")));
        write("effects",h+data+"NA\t.02\t0.3\n");
        assertEquals(2,cmd("contrast","bad","--input",f.toString()));assertFalse(Files.exists(dir.resolve("bad/contrasts.tsv")));
    }
    @Test void rejectsUncalibratableAndMissingFiles()throws Exception{
        Path a=write("A",HEAD+line("r1",1,"A","C",100000,.5,1));
        assertEquals(2,cmd("analyze","bad","--a",a.toString(),"--b",a.toString(),"--parameters",parameters().toString()));
        assertFalse(Files.exists(dir.resolve("bad/results.tsv")));
        assertEquals(3,cmd("analyze","skip","--a",dir.resolve("missing").toString(),"--b",a.toString(),"--parameters",parameters().toString()));
    }
    @Test void strictDecisionAndMillionBaseBoundary()throws Exception{
        assertFalse(CcGwasModel.nominal(5e-8,1e-5));assertFalse(CcGwasModel.nominal(1e-8,1e-4));
        assertTrue(CcGwasModel.nominal(Math.nextDown(5e-8),Math.nextDown(1e-4)));
        var exact=CcGwasModel.exact("E",.1,.1);
        var lead=marker("lead",1,9,-6); var close=marker("r",1000000,40,40); var distant=marker("r",1000001,40,40);
        assertTrue(CcGwasScan.tagged(List.of(lead,close),0,exact,0));
        assertFalse(CcGwasScan.tagged(List.of(lead,distant),0,exact,0));
    }
    private CcGwasScan.Marker marker(String id,int bp,double a,double b){
        return new CcGwasScan.Marker(id,1,bp,"A","C",a,b,.01,.01,.1,.1,100000,100000);
    }
    @Test void modelIncludesFullErrorCovarianceAndAllPrevalenceCorners()throws Exception{
        var p=CcGwasNative.parameters(parameters());p.put("K_A1A0_high","0.15");p.put("K_B1B0_low","0.05");
        var m=CcGwasModel.fit(p,1e-5,2e-5,new ArrayList<>());
        assertEquals(.1,m.rho);assertEquals(.85,m.weights.get(4).a());assertEquals(-.95,m.weights.get(4).b());
        assertTrue(m.weights.get(0).a()>0 && m.weights.get(0).b()<0);
        p.put("rg_A1A0_B1B0","0.800000001");assertThrows(java.io.IOException.class,()->CcGwasModel.fit(p,1e-5,2e-5,new ArrayList<>()));
    }
}
