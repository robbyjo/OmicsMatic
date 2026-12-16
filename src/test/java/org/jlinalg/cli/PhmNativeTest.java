/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class PhmNativeTest {
    @TempDir Path temp;

    private PhmNative.Panel control(){
        var groups=new ArrayList<PhmNative.Feature>();
        for(int j=0;j<30;j++){
            var f=new PhmNative.Feature("g"+j,new double[]{(j%6)/2.0},(j/6)/2.0);
            for(int k=0;k<3;k++) f.add(new PhmNative.Site(3L*j+k+1,"s"+k,
                    (j%6>2 && k==0?4.5:-1.6)+(j%4)*.2,-.2*k,k==0?1:0));
            groups.add(f);
        }
        return new PhmNative.Panel(List.of("cell"),groups,90,0);
    }
    @Test void matchesPublishedWorkflowExecutableWithoutPeak() throws Exception {
        var fit=PhmNative.fit(control(),0,false);
        assertEquals(22,fit.iteration());
        assertArrayEquals(new double[]{-3.7994786176084734,2.7512776167118083,.34118792038227014},fit.beta(),1e-8);
        assertEquals(1.8128958611990773,fit.information()[1][1],1e-8);
    }
    @Test void matchesPublishedWorkflowExecutableWithBinaryPeak() throws Exception {
        var fit=PhmNative.fit(control(),0,true);
        assertEquals(19,fit.iteration());
        assertEquals(14.696521,fit.peakBeta(),1e-5);
        assertArrayEquals(new double[]{-3.797383204196948,2.7598160009016115,.33963156540257855},fit.beta(),1e-8);
        assertEquals(1.8400095780057222,fit.information()[1][1],1e-8);
    }
    @Test void unequalVariantPriorsAndNullMass(){
        var f=new PhmNative.Feature("g",new double[]{0},0);
        f.add(new PhmNative.Site(1,"a",Math.log(2),1000,0));
        f.add(new PhmNative.Site(2,"b",Math.log(6),1000+Math.log(3),1));
        var r=PhmNative.region(f,Math.log(.25),0);
        assertEquals(5,Math.exp(r.logBF()),1e-11);
        assertEquals(5.0/9,r.posterior(),1e-12);
        assertEquals(.75,r.priorPeak(),1e-12);
        assertEquals(.9,r.posteriorPeak(),1e-12);
    }
    @Test void collapsedInformationIsExplicit(){
        var result=PhmNative.inference(5,new double[3][3]);
        assertEquals("SINGULAR_WORKFLOW_FALLBACK",result.status());
        assertEquals(0,result.logOR()); assertEquals(1,result.se());
    }
    @Test void parserAllowsOverlapAndTracksMissingOrDuplicateKeys() throws Exception {
        Path f=temp.resolve("f.tsv"),a=temp.resolve("a.tsv");
        Files.writeString(f,"feature\tcell\tbaseline\na\t1\t2\nb\t3\t4\nc\t5\t6\n");
        String rows="feature\tvariant\tlog_bf\tlog_prior\tpeak\na\tv\t0\t0\t1\nb\tv\t1.5\t0\t0\n";
        Files.writeString(a,rows);
        assertEquals(1,PhmNative.read(f,a,"peak").excluded());
        Files.writeString(a,rows+"a\tv\t0\t0\t1\n");
        assertThrows(java.io.IOException.class,()->PhmNative.read(f,a,"peak"));
        Files.writeString(a,rows+"a\tv2\t0\t0\t.5\n");
        assertThrows(java.io.IOException.class,()->PhmNative.read(f,a,"peak"));
    }
}
