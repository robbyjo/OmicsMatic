/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AmpliconArchitectWorkflowTest {
    @TempDir Path root;
    final ByteArrayOutputStream errors=new ByteArrayOutputStream();
    private String file(String name,String body) throws IOException {return Files.writeString(root.resolve(name),body).toString();}
    private int run(String... args) {
        var all=new ArrayList<>(List.of("ampliconarchitect"));all.addAll(List.of(args));
        return JLinAlgCli.run(all.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),new PrintStream(errors));
    }
    private String balanced() throws IOException {
        return file("balance","constraint\tedge\tcoefficient\nR1\tS1\t1\nR2\tS1\t1\nR1\tJ1\t-1\nR2\tJ1\t-1\n");
    }
    @Test void fitsPoissonFlowsWithDependentEndpointEquations() throws Exception {
        String edges=file("edges","edge\tc\tobserved\nS1\t1\t10\nJ1\t2\t14\n");
        Path out=root.resolve("fit");
        assertEquals(0,run("fit-flow","--edges",edges,"--balance",balanced(),"--out",out.toString()),errors.toString());
        var copies=Files.readAllLines(out.resolve("copies.tsv"));
        assertEquals(8,Double.parseDouble(copies.get(1).split("\t")[1]),1e-7);
        assertEquals(8,Double.parseDouble(copies.get(2).split("\t")[1]),1e-7);
    }
    @Test void zeroSupportJunctionCanReachBoundary() throws Exception {
        String edges=file("edges","edge\tc\tobserved\nS1\t1\t10\nJ1\t1\t10\nJ2\t3\t0\n");
        String balance=file("balance","constraint\tedge\tcoefficient\nR1\tS1\t1\nR1\tJ1\t-1\nR2\tS1\t1\nR2\tJ1\t-1\nR1\tJ2\t-1\nR2\tJ2\t-1\n");
        Path out=root.resolve("fit");
        assertEquals(0,run("fit-flow","--edges",edges,"--balance",balance,"--out",out.toString()),errors.toString());
        var copy=Files.readAllLines(out.resolve("copies.tsv"));
        assertEquals(10,Double.parseDouble(copy.get(1).split("\t")[1]),1e-6);
        assertEquals(0,Double.parseDouble(copy.get(3).split("\t")[1]),1e-6);
    }
    @Test void detectsImpossiblePositiveSupportAndDoesNotPresentAnEstimate() throws Exception {
        String edges=file("edges","edge\tc\tobserved\nS1\t1\t4\nJ1\t1\t2\n");
        String b=file("bad","constraint\tedge\tcoefficient\nR1\tS1\t1\nR2\tS1\t1\nR2\tJ1\t-1\n");
        Path out=root.resolve("fit");
        assertEquals(2,run("fit-flow","--edges",edges,"--balance",b,"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("copies.tsv")));
    }
    @Test void highCopyComponentCannotMaskAnImpossibleLowSupportEdge() throws Exception {
        String edges=file("edges","edge\tc\tobserved\nS1\t1\t1\nS2\t1\t100000000\nJ1\t1\t1\nJ2\t1\t100000000\n");
        String b=file("bal","constraint\tedge\tcoefficient\nR1\tS1\t1\nR2\tS1\t1\nR2\tJ1\t-1\nR3\tS2\t1\nR3\tJ2\t-1\nR4\tS2\t1\nR4\tJ2\t-1\n");
        Path dest=root.resolve("bad");
        assertEquals(2,run("fit-flow","--edges",edges,"--balance",b,"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("No balanced flow"));
        assertFalse(Files.exists(dest.resolve("copies.tsv")));
    }
    @Test void retainsExactStructuralZerosInAFiniteModel() throws Exception {
        String edges=file("edges","edge\tc\tobserved\nS1\t1\t0\nS2\t1\t5\nJ1\t1\t0\nJ2\t1\t5\n");
        String b=file("bal","constraint\tedge\tcoefficient\nR1\tS1\t1\nR2\tS1\t1\nR2\tJ1\t-1\nR3\tS2\t1\nR3\tJ2\t-1\nR4\tS2\t1\nR4\tJ2\t-1\n");
        Path dest=root.resolve("finite");
        assertEquals(0,run("fit-flow","--edges",edges,"--balance",b,"--out",dest.toString()),errors.toString());
        assertEquals(List.of("edge\tcopy_number","S1\t0.0","S2\t5.0","J1\t0.0","J2\t5.0"),Files.readAllLines(dest.resolve("copies.tsv")));
    }
    @Test void countsEachTumorOncePerSideOfAHalfOpenTile() throws Exception {
        String e=file("endpoints","tumor_id\tamplicon_number\tchrom1\tpos1\tchrom2\tpos2\nT1\t1\tchr1\t9\tchr1\t12\nT1\t2\tchr1\t5\tchr1\t1\nNA\t3\tchr1\t7\tNA\tNA\nT2\t1\tchr1\t10\tchr1\t20\n");
        String tiles=file("tiles","chr\tstart\tend\nchr1\t0\t10\nchr1\t10\t20\nchr1\t0\t10\n");
        Path out=root.resolve("bins");
        assertEquals(0,run("endpoint-bins","--edges",e,"--tiles",tiles,"--out",out.toString()));
        assertEquals(List.of("chr\tstart\tend\tn1\tn2\tn","chr1\t0\t10\t2\t1\t3","chr1\t10\t20\t1\t1\t2","chr1\t0\t10\t2\t1\t3"),Files.readAllLines(out.resolve("endpoint-bins.tsv")));
    }
    @Test void appliesRPropTestContinuityCorrection() throws Exception {
        String groups=file("groups","group\toverlap\ttotal\nA\t10\t20\nB\t2\t20\n");
        Path out=root.resolve("test");
        assertEquals(0,run("compare-overlap","--counts",groups,"--out",out.toString()));
        var stats=Files.readAllLines(out.resolve("comparison.tsv")).get(1).split("\t");
        assertEquals(.5,Double.parseDouble(stats[1]),0);
        assertEquals(.35*.35/(.3*.7*.1),Double.parseDouble(stats[2]),1e-13);
    }
    @Test void skipsAbsentOriginalRuntimeInputs() {
        Path out=root.resolve("skip");
        assertEquals(3,run("run-original","--bam",root.resolve("missing.bam").toString(),"--seeds","seeds","--out",out.toString()));
        assertTrue(errors.toString().contains("SKIP3"));
    }
}
