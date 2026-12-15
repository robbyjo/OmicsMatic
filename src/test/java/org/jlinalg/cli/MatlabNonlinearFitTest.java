/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatlabNonlinearFitTest {
    @TempDir Path dir;

    @Test void misraAdsorptionRecoversNistCertifiedEstimatesAndUncertainties() throws IOException {
        // NIST Statistical Reference Datasets, Misra1a (observed pressure and volume).
        double[] p = {77.6,114.9,141.1,190.8,239.9,289,332.8,378.4,434.8,477.3,536.8,593.1,689.1,760};
        double[] v = {10.07,14.73,17.94,23.93,29.61,35.18,40.02,44.82,50.76,55.05,61.01,66.40,75.47,81.78};
        var rows = new ArrayList<MatlabNonlinearSolver.Row>();
        for (int i = 0; i < p.length; i++) rows.add(new MatlabNonlinearSolver.Row(i,new double[]{p[i]},v[i]));
        var model = MatlabNonlinearFormula.compile("@(b,x)b(1).*(1-exp(-b(2).*x(:,1)))",2,1);
        var fit = new MatlabNonlinearSolver(rows,model,false).fit(new double[]{500,0.0001},1000);
        assertEquals(238.94212918,fit.coefficients()[0],2e-5);
        assertEquals(0.00055015643181,fit.coefficients()[1],1e-10);
        assertEquals(2.7070075241,fit.se()[0],1e-5);
        assertEquals(0.0000072668688436,fit.se()[1],1e-10);
        assertEquals(0.12455138894,fit.rss(),1e-10);
        assertEquals(12,fit.df()); assertEquals(2,fit.rank());
    }

    @Test void unidentifiedParametersHaveMissingIntervals() throws IOException {
        Path input = dir.resolve("x.tsv");
        Files.writeString(input,"x\ty\n1\t2\n2\t3\n3\t6\n4\t7\n");
        var warnings = new ArrayList<String>();
        MatlabNonlinearFit.run(Map.of("input",input.toString(),"x","x","y","y","formula","(b1+b2)*x1",
                "initial","1,2"),dir,new HashMap<>(),warnings);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Rank-deficient")),warnings.toString());
        assertTrue(Files.readString(dir.resolve("coefficients.tsv")).contains("\tNA\tNA\tNA"));
    }

    @Test void pulsePeakAndPostpeakHalfCrossingAreDistinctTimes() {
        double[] b = {0.7,30,3.1,0.55};
        double[] v = MatlabNonlinearPulse.landmarks(b,7);
        assertNotNull(v);
        assertEquals(0,MatlabNonlinearPulse.value(b,0));
        assertTrue(v[0]>3.1 && v[0]<4.2 && v[2]>v[0]);
        assertTrue(MatlabNonlinearPulse.value(b,v[0]-.001)<v[1]);
        assertTrue(MatlabNonlinearPulse.value(b,v[0]+.001)<v[1]);
        assertEquals(v[1]/2,MatlabNonlinearPulse.value(b,v[2]),1e-12);
        assertEquals(v[2]-v[0],v[3]);
    }

    @Test void savedFitCanChangeConfidenceLevelWithoutRefitting() throws IOException {
        Path input = dir.resolve("x.tsv"), fit = Files.createDirectory(dir.resolve("fit"));
        Files.writeString(input,"x\ty\n1\t1.9\n2\t3.8\n3\t6.2\n4\t8.1\n");
        MatlabNonlinearFit.run(Map.of("input",input.toString(),"x","x","y","y","formula","b1*x1",
                "initial","1"),fit,new HashMap<>(),new ArrayList<>());
        MatlabNonlinearIntervals.run(Map.of("fit",fit.toString(),"alpha","0.05"),dir,new HashMap<>(),new ArrayList<>());
        assertArrayEquals(Files.readAllBytes(fit.resolve("coefficients.tsv")),Files.readAllBytes(dir.resolve("coefficients.tsv")));
        Path wider = Files.createDirectory(dir.resolve("wider"));
        MatlabNonlinearIntervals.run(Map.of("fit",fit.toString(),"alpha","0.01"),wider,new HashMap<>(),new ArrayList<>());
        double low = Double.parseDouble(Files.readAllLines(dir.resolve("coefficients.tsv")).get(1).split("\t")[3]);
        double wideLow = Double.parseDouble(Files.readAllLines(wider.resolve("coefficients.tsv")).get(1).split("\t")[3]);
        assertTrue(wideLow < low);
    }

    @Test void formulaChecksSymbolsAndPreservesPowerPrecedence() {
        var f = MatlabNonlinearFormula.compile("-x1^2 + b1*x1^-2",1,1);
        assertEquals(64,MatlabNonlinearFormula.compile("2^3^2",1,1).at(new double[]{0},new double[]{0}));
        assertEquals(-3.5,f.at(new double[]{2},new double[]{2}));
        assertThrows(IllegalArgumentException.class,() -> MatlabNonlinearFormula.compile("b2+x1",1,1));
        assertThrows(IllegalArgumentException.class,() -> MatlabNonlinearFormula.compile("eval(b1)",1,1));
    }
}
