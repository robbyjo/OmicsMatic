/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GenesisM2Test {
    @TempDir Path tmp;
    private final List<String> warnings=new ArrayList<>();
    private static final String HEADER="SNP\tCHR\tBP\tNstar\tLD.score.correct\tTaggingSNPs\tHM3\n";
    private static final String PANEL=HEADER+
            "rs1\t1\t10\t2\t1.25\trs1,rs2\t1\n"+
            "rs2\t1\t20\t3\t1.75\trs1,rs2,rs3\t1\n"+
            "rs3\t1\t30\t1\t1\trs3\t0\n"+
            "rs4\t1\t40\t1\t1\trs4\t1\n"+
            "rs5\t1\t50\t1\t1\trs5\t1\n";

    private Pin write(String name,String text) throws IOException {
        return Pin.read(Files.writeString(tmp.resolve(name),text));
    }

    private GenesisM2Input.Input prepare(String stats,String reference,boolean filter) throws IOException {
        return GenesisM2Input.prepare(write("stats","SNP\tZ\tN\n"+stats),write("ld",reference),
                new GenesisM2Input.Settings("",filter,5,0,0,0,false),warnings);
    }

    @Test void quantileInterpolatesBeforeTheJoin() throws IOException {
        var d=prepare("rs1\t2\t100\nrs2\t3\t100\nrs3\t1\t100\nrs4\t-9\t100\nrs5\t4\t75\nrs6\t1\t150\n",PANEL,true);
        assertEquals(.67*125,d.cutoff(),1e-10);
        assertEquals(1,d.unmatched());
        assertEquals(1,d.lowN());
        assertEquals(1,d.outsideHm3());
        assertEquals(1,d.extreme());
        assertEquals(1,d.missedTags());
        assertArrayEquals(new int[]{2,3},d.nstar());
        assertArrayEquals(new int[]{0,1},d.tags()[1]);
        assertArrayEquals(new String[]{"rs1","rs2"},d.snps());
    }

    @Test void repeatedSummaryRowsTargetTheLastPassingRow() throws IOException {
        var d=prepare("rs1\t-1\t100\nrs1\t1.2\t100\nrs1\t10\t100\nrs2\t2\t100\n",PANEL,true);
        assertArrayEquals(new double[]{-1,1.2,2},d.z());
        assertArrayEquals(new int[]{1,2},d.tags()[0]);
        assertArrayEquals(new int[]{1,2},d.tags()[2]);
        assertEquals(2,d.selfTags());
        assertEquals(1,d.repeated());
        assertTrue(warnings.stream().anyMatch(w->w.contains("last retained")));
    }

    @Test void rejectsUnorderedRepeatsAndWrongTagCount() {
        assertThrows(IOException.class,()->prepare("rs1\t0\t50\nrs2\t1\t50\nrs1\t2\t50\n",PANEL,true));
        assertThrows(IOException.class,()->prepare("rs1\t0\t50\nrs2\t1\t50\n",PANEL.replace("rs1,rs2,rs3","rs1,rs2"),false));
    }

    @Test void assignsRegionalCountsAndChecksPar() throws IOException {
        var opts=new GenesisM2Input.Settings("X",true,2,101,99,0,false);
        var panel=write("ref",HEADER+"rs1\t23\t100\t1\t1\trs1\t1\nrs2\t25\t30\t1\t1\trs2\t1\n");
        var stats=write("sum","SNP\tCHR\tBP\tBETA\tSE\nrs1\t23\t100\t0.5\t0.25\nrs2\t23\t30\t-0.2\t0.2\n");
        var d=GenesisM2Input.prepare(stats,panel,opts,warnings);
        assertArrayEquals(new double[]{101,99},d.n());
        assertArrayEquals(new double[]{2,-1},d.z());
        assertTrue(warnings.stream().anyMatch(w->w.contains("IS_PAR")));
        var bad=write("bad","SNP\tCHR\tBP\tBETA\tSE\tIS_PAR\nrs2\t23\t30\t0.5\t0.25\tno\n");
        assertThrows(IOException.class,()->GenesisM2Input.prepare(bad,panel,opts,warnings));
    }

    // Deterministic mixture. The reference call uses Zhang GENESIS 1.0 at e4e6894d,
    // filter=FALSE, c0=10, M=10000, cores=2, modelcomponents=2, qqplot=FALSE.
    private long state=3985;
    private double uniform() {
        state=state*16807%2147483647;
        return state/2147483647.0;
    }

    private GenesisM2Input.Input mixture() throws IOException {
        StringBuilder panel=new StringBuilder(HEADER), stats=new StringBuilder();
        int size=6000;
        for (int i=1;i<=size;i++) {
            int ns=10+i%20, k=0;
            double score=1+.35*(ns-1);
            var tags=new StringJoiner(",");
            for (int j=0;j<ns;j++) {
                if (uniform()<.01) k++;
                tags.add("rs"+((i-1+j)%size+1));
            }
            double z=-6;
            for (int j=0;j<12;j++) z+=uniform();
            z*=Math.sqrt(1.3+6*k*score/ns);
            panel.append("rs"+i+"\t1\t"+i+"\t"+ns+"\t"+score+"\t"+tags+"\t1\n");
            stats.append("rs"+i+"\t"+z+"\t50000\n");
        }
        return prepare(stats.toString(),panel.toString(),false);
    }

    @Test void iterationLimitWarnsAndDoesNotClaimConvergence() throws IOException {
        var d=mixture();
        var r=GenesisM2.fit(d.z(),d.n(),d.ld(),d.nstar(),d.tags(),10000,1,warnings);
        assertEquals(1,r.iterations());
        assertFalse(r.converged());
        assertTrue(warnings.stream().anyMatch(w->w.contains("did not converge")));
    }

    @Test void rejectsInvalidTagAndUnidentifiableConstantLd() throws IOException {
        var d=mixture();
        d.tags()[0][0]=d.z().length;
        assertThrows(IOException.class,()->GenesisM2.fit(d.z(),d.n(),d.ld(),d.nstar(),d.tags(),10000,2,warnings));
        d.tags()[0][0]=0;
        Arrays.fill(d.ld(),1);
        assertThrows(IOException.class,()->GenesisM2.fit(d.z(),d.n(),d.ld(),d.nstar(),d.tags(),10000,2,warnings));
    }

    @Test void nativeMixtureAgreesWithOriginalIncludingNonsymmetricSandwich() throws IOException {
        var d=mixture();
        var r=GenesisM2.fit(d.z(),d.n(),d.ld(),d.nstar(),d.tags(),10000,3000,warnings);
        assertTrue(r.converged());
        assertEquals(11,r.c0());
        assertEquals(.005529666514037888,r.pi(),1e-11);
        assertEquals(.003392783373761931,r.sePi(),1e-11);
        assertEquals(.00013931207194521037,r.sigma2(),1e-13);
        assertEquals(5.4901698218765765e-5,r.seSigma2(),1e-13);
        assertEquals(9.598678188663099e-6,r.a(),1e-14);
        assertEquals(1.6926233471696653e-6,r.seA(),1e-14);
        assertEquals(.007703492992366668,r.h2(),1e-11);
        assertEquals(.002323875785532532,r.seH2(),1e-11);
        assertEquals(55.29666514037888,r.causal(),1e-7);
        assertEquals(33.92783373761931,r.seCausal(),1e-7);
        assertEquals(22273.788987316177,r.llk(),1e-7);
        assertEquals(5.568337575434059,r.ds(),1e-8);
        assertEquals(-44478.367903050275,r.bic(),1e-6);
        assertEquals(2096470.38133194,r.information()[0][0],.01);
        assertEquals(173355720.326172,r.j()[0][1],.3);
        assertEquals(175575837.339626,r.j()[1][0],.3);
        assertEquals(-1.7212680108182e-7,r.covariance()[0][1],1e-15);
        assertEquals(-1.67414145429284e-7,r.covariance()[1][0],1e-15);
    }
}
