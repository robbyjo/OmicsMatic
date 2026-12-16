/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PeacokAssociationTest {
    @TempDir Path root;
    private List<String> run(String op,String input,String text,String... options)throws Exception {
        var p=root.resolve("input.tsv");Files.writeString(p,text);var out=root.resolve("result");
        var args=new ArrayList<>(List.of(op,input,p.toString(),"--out",out.toString()));args.addAll(Arrays.asList(options));
        assertEquals(0,PeacokAssociation.run(args.toArray(String[]::new),System.out,System.err));
        return Files.readAllLines(out.resolve("associations.tsv"));
    }
    @Test void fisherOrientationAndConditionalInterval()throws Exception {
        var t=run("fisher","--counts","term\tcase_carrier\tcase_noncarrier\tcontrol_carrier\tcontrol_noncarrier\ntest\t1\t9\t11\t3\n");
        var v=t.get(1).split("\\t");assertEquals(.00275945618522008,Double.parseDouble(v[5]),1e-14);
        assertEquals(.0372331172505707,Double.parseDouble(v[7]),1e-10);
        assertEquals(1./33,Double.parseDouble(v[10]),1e-12);assertEquals(1./33*Math.exp(-1.96*Math.sqrt(1.+1./9+1./11+1./3)),Double.parseDouble(v[11]),1e-12);
        assertEquals("TESTED",v[13]);
    }
    @Test void summaryCountsPrecedeCovariateMissingnessAndRespectStrata()throws Exception {
        String x="sample\ty\tg\tc\tstratum\n1\t1\t0\t1\tA\n2\t2\t0\t0\tA\n3\t4\t1\t0\tA\n4\t7\t1\t1\tA\n5\t9\t2\tNA\tA\n6\t1\t0\t1\tB\n7\t2\t0\t0\tB\n";
        var t=run("quantitative","--input",x,"--phenotype","y","--genotypes","g","--covariates","c","--stratum","stratum");
        String[] a=t.get(1).split("\\t");assertEquals("5",a[3]);assertEquals("3",a[4]);assertEquals("7.0",a[6]);assertEquals("4",a[8]);
        assertEquals(4,Double.parseDouble(a[10]),1e-11);
        assertEquals("GENOTYPE_ALIASED",t.get(2).split("\\t")[16]);
    }
    @Test void aliasWithLaterCovariateRetainsGenotypeEffect()throws Exception {
        String x="sample\ty\tg\tduplicate\n1\t1\t0\t0\n2\t3\t0\t0\n3\t4\t1\t1\n4\t6\t1\t1\n";
        var t=run("quantitative","--input",x,"--phenotype","y","--genotypes","g","--covariates","duplicate");
        String[] v=t.get(1).split("\\t");assertEquals("2",v[9]);assertEquals(3,Double.parseDouble(v[10]),1e-11);assertEquals("duplicate",v[15]);assertEquals("ESTIMATED",v[16]);
    }
    @Test void zeroAndDegenerateTablesRemainExplicit()throws Exception {
        var t=run("fisher","--counts","case_carrier\tcase_noncarrier\tcontrol_carrier\tcontrol_noncarrier\n0\t0\t0\t0\n0\t3\t0\t4\n");
        assertTrue(t.get(1).endsWith("EMPTY_TABLE"));assertTrue(t.get(2).endsWith("DEGENERATE_MARGINS"));
    }
}
