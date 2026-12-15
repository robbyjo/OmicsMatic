/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class QvalueNativeTest {
    @TempDir Path temp;
    private static double[] skewed(){
        double[] p=new double[101];for(int i=0;i<100;i++)p[i]=Math.pow((i+1)/101.,5);p[100]=.999;return p;
    }
    @Test void defaultAndLogSmoothingAgreeWithBioconductor234()throws Exception{
        var a=QvalueNative.analyze(skewed(),Map.of(),true,false);
        var b=QvalueNative.analyze(skewed(),Map.of("smooth-log","true"),true,false);
        assertEquals(.303377637443982,a.pi0(),2e-7);
        assertEquals(.291836999499784,a.pi0Smooth()[17],2e-7);
        assertEquals(.296755397496057,b.pi0(),2e-7);
    }
    @Test void closedFormBootstrapAndSingleLambda()throws Exception{
        assertEquals(.27002700270027,QvalueNative.analyze(skewed(),Map.of("pi0-method","bootstrap"),false,false).pi0(),2e-15);
        double[] p={.5,.1,.02,.01};
        var x=QvalueNative.analyze(p,Map.of("lambda",".5"),true,false);
        assertEquals(.5,x.pi0()); assertEquals(.5,x.pi0Lambda()[0]);
    }
    @Test void suppliedPi0TiesMissingAndPfdrZero()throws Exception{
        double[] p={.2,Double.NaN,.001,.2,0,1};
        var x=QvalueNative.analyze(p,Map.of("pi0",".5"),true,false);
        assertEquals(.125,x.qvalues()[0],1e-15);assertEquals(x.qvalues()[0],x.qvalues()[3]);assertEquals(0,x.qvalues()[4]);
        var y=QvalueNative.analyze(p,Map.of("pi0",".5","pfdr","true"),true,false);
        assertTrue(Double.isNaN(y.qvalues()[1]));assertTrue(Double.isNaN(y.qvalues()[4]));
        assertEquals(.125/(1-Math.pow(.8,5)),y.qvalues()[0],1e-15);
    }
    @Test void probitLocalDensityWithMonotoneTruncation()throws Exception{
        double[] p={.001,.04,.1,.2,.3,.35,.42,.47,.54,.63,.78,.94,.995};
        var x=QvalueNative.analyze(p,Map.of("pi0-method","bootstrap"),true,true);
        assertEquals(.0569881738680865,x.lfdr()[0],5e-6);assertEquals(1,x.lfdr()[7]);
        for(int i=1;i<p.length;i++)assertTrue(x.lfdr()[i]>=x.lfdr()[i-1] && x.lfdr()[i]<=1);
    }
    @Test void invalidFamilyAndUnestimableTailsFail(){
        assertThrows(IOException.class,()->QvalueNative.analyze(new double[]{.01,.02},Map.of(),true,false));
        assertThrows(IOException.class,()->QvalueNative.analyze(new double[]{.01,.02},Map.of("lambda",".5"),true,false));
        assertThrows(IOException.class,()->QvalueNative.analyze(new double[]{.1,2},Map.of("pi0","1"),true,false));
        assertThrows(IOException.class,()->QvalueNative.analyze(new double[]{Double.NaN},Map.of(),true,false));
    }
    @Test void allZeroTruncationPreservesComputedNaNAndMissing()throws Exception{
        Path p=temp.resolve("zero.tsv"),out=temp.resolve("truncated");
        Files.writeString(p,"p\n0\nNA\n0\n");
        assertEquals(0,QvalueNative.run(new String[]{"truncp","--input",p.toString(),"--pi0",".5","--lfdr-out","false","--out",out.toString()},System.out,System.err));
        var rows=Files.readAllLines(out.resolve("rows.tsv"));
        assertEquals("NaN",rows.get(1).split("\t")[3]);
        assertEquals("NA",rows.get(2).split("\t")[3]);
        var missing=QvalueNative.analyze(new double[]{Double.NaN},Map.of("pi0",".5"),true,false);
        assertEquals(.5,missing.pi0());assertTrue(Double.isNaN(missing.qvalues()[0]));
    }
    @Test void quotedIdentifiersAndMissingRowsRemainInOrder()throws Exception{
        Path p=temp.resolve("source.tsv"),out=temp.resolve("out");
        Files.writeString(p,"id\tprob\n\"a \"\"sample\"\"\"\t.1\nb\tNA\n\"a \"\"sample\"\"\"\t.01\n");
        assertEquals(0,QvalueNative.run(new String[]{"estimate","--input",p.toString(),"--p-column","prob","--id-column","id","--pi0","1","--lfdr-out","false","--fdr-level",".05","--out",out.toString()},System.out,System.err));
        var lines=Files.readAllLines(out.resolve("rows.tsv"));
        assertEquals(4,lines.size());assertTrue(lines.get(2).endsWith("NA\tNA\tNA\tNA"));assertTrue(lines.get(3).endsWith("\tTRUE"));
    }
}
