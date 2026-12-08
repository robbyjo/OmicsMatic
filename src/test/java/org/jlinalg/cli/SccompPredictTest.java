/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SccompPredictTest {
    @TempDir Path dir;

    private Path input(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name), data);
    }

    private Map<String,String> options(String coefs, String design) throws IOException {
        return new HashMap<>(Map.of("coefficients",input("coefs",coefs).toString(),
                "design",input("design",design).toString(),"draw-output","true"));
    }

    @Test void preservesChainAndDrawAndUsesTheMeanOfPerDrawSoftmax() throws IOException {
        var options = options("chain\tdraw\tcell_group\tparameter\tbeta\n"
                + "x\t1\tA\tt\t0\ny\t1\tB\ti\t0\nx\t1\tB\ti\t1000\n"
                + "x\t1\tB\tt\t0\nx\t1\tA\ti\t1000\ny\t1\tA\tt\t0\n"
                + "y\t1\tB\tt\t0\ny\t1\tA\ti\t1.0986122886681098\n", "sample\tt\ti\nS\t8\t1\n");
        options.put("observed", input("obs","sample\tcell_group\tcount\nS\tB\t2\nS\tA\t6\n").toString());
        SccompPredict.run(options,dir,new HashMap<>(),new ArrayList<>());
        String[] a = Files.readAllLines(dir.resolve("predictions.tsv")).get(1).split("\t");
        assertEquals("A",a[1]);
        assertEquals(.625,Double.parseDouble(a[2]),1e-15);
        assertEquals(.50625,Double.parseDouble(a[3]),1e-15);
        assertEquals(.74375,Double.parseDouble(a[4]),1e-15);
        assertEquals(.125,Double.parseDouble(Files.readAllLines(dir.resolve("residuals.tsv")).get(1).split("\t")[2]),1e-15);
        assertEquals(5, Files.readAllLines(dir.resolve("prediction-draws.tsv")).size());
    }

    @Test void ignoresVariabilityAndWarnsForSubdesignAndUndefinedResiduals() throws IOException {
        var opt=options("component\tparameter\tcell_group\tdraw\tvalue\n"
                + "composition\ti\tA\t1\t2\ncomposition\ti\tB\t1\t-2\n"
                + "composition\tx\tA\t1\t5\ncomposition\tx\tB\t1\t-5\n"
                + "variability\ti\tA\t1\t1\n", "sample\ti\ns\t1\n");
        opt.put("observed", input("zero","sample\tcell_group\tcount\ns\tA\t0\ns\tB\t0\n").toString());
        var warnings=new ArrayList<String>();
        SccompPredict.run(opt,dir,new HashMap<>(),warnings);
        assertEquals(3,warnings.size());
        assertTrue(Files.readString(dir.resolve("residuals.tsv")).contains("NaN\t0.0"));
    }

    @Test void preservesBlankOriginalChainAndRejectsMixedIdentifiers() throws IOException {
        String header="chain\tdraw\tparameter\tcell_group\tbeta\n";
        var opts=options(header+"\t1\ti\tA\t0\n\t1\ti\tB\t0\n","sample\ti\ns\t1\n");
        var warnings=new ArrayList<String>();
        SccompPredict.run(opts,dir,new HashMap<>(),warnings);
        assertTrue(warnings.get(0).contains("unlabelled"));
        assertTrue(Files.readString(dir.resolve("prediction-draws.tsv")).contains("s\tA\t\t1\t0.5"));
        opts=options(header+"1\t1\ti\tA\t0\n\t1\ti\tB\t0\n","sample\ti\ns\t1\n");
        var mixed=opts;
        assertThrows(IOException.class,()->SccompPredict.run(mixed,dir,new HashMap<>(),new ArrayList<>()));
    }

    @Test void rejectsMissingAndDuplicateCoefficientKeys() throws IOException {
        String head="draw\tparameter\tcell_group\tbeta\n";
        String entries="1\ti\tA\t0\n1\ti\tB\t0\n";
        for(String tail:List.of("2\ti\tA\t0\n", "1\ti\tA\t0\n")){
            var opts=options(head+entries+tail,"sample\ti\ns\t1\n");
            assertThrows(IOException.class,()->SccompPredict.run(opts,dir,new HashMap<>(),new ArrayList<>()));
        }
    }
}
