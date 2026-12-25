/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GctaFixedContrastTest {
    @TempDir Path dir;
    int seq;
    String put(String name,String data) throws IOException {
        return Files.writeString(dir.resolve(name),data).toString();
    }
    Path run(int code,String format,String file,String... args) throws IOException {
        Path out=dir.resolve("result"+(++seq));
        var cmd=new ArrayList<>(List.of("fixed-contrast","--format",format,"--input",file,"--out",out.toString()));
        cmd.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        try (var p=new PrintStream(log)) {
            assertEquals(code,GctaWorkflowCli.run(cmd.toArray(String[]::new),p,p),log.toString());
        }
        assertEquals(code==0,Files.exists(out.resolve("results.tsv")));
        if (code!=0) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==2?"FAIL2":"SKIP3"));
        return out;
    }
    String weights() throws IOException { return put("wc","id\tterm\tweight\nD\tv\t1\nD\tu\t-1\n"); }
    String effects() throws IOException { return put("b","term\tbeta\tse\nu\t2\t3\nv\t-1\t2\n"); }
    String pairs() throws IOException { return put("pair","id\twithin\tbetween\tmean_size\tlambda\nY\tu\tv\t2\t1\n"); }
    String matrix() throws IOException { return put("vc","term\tv\tu\nv\t4\t-3\nu\t-3\t9\n"); }
    String[] result(Path out) throws IOException {
        return Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
    }

    @Test void rowAndColumnNamesAlign() throws IOException {
        var r=result(run(0,"effects",effects(),"--covariance",matrix(),"--contrasts",weights()));
        assertEquals(-3,Double.parseDouble(r[1]),1e-12);
        assertEquals(19,Double.parseDouble(r[3]),1e-12);
        var p=result(run(0,"effects",effects(),"--covariance",matrix(),"--predictions",pairs()));
        assertEquals(1.25,Double.parseDouble(p[4]),1e-12);
        assertEquals(6.75,Double.parseDouble(p[6]),1e-12);
    }

    @Test void invalidMatrixOrPlanFails() throws IOException {
        for (String s:List.of("v\t4\t-2\nu\t-3\t9","v\t4\t7\nu\t7\t9","v\t4\t-3\nv\t-3\t9",
                "v\t4\t-3","v\t4\tNaN\nu\tNaN\t9","v\t4\t-3\nu\t-3\t4"))
            run(2,"effects",effects(),"--covariance",put("vc","term\tv\tu\n"+s+"\n"),"--contrasts",weights());
        for (String s:List.of("X\tu\t1\nX\tu\t2","X\tw\t1","X\tu\t0"))
            run(2,"effects",effects(),"--covariance",matrix(),"--contrasts",put("bad","id\tterm\tweight\n"+s+"\n"));
        run(2,"effects",effects(),"--covariance",matrix(),"--contrasts",weights(),"--predictions",pairs());
    }

    @Test void glsPreservesFullCovarianceAndIntercept() throws IOException {
        var design=put("design","id\ty\tu\tv\na\t0\t1\t0\nb\t4\t1\t1\nc\t5\t1\t2\n");
        var covariance=put("V","id\tb\ta\tc\nc\t0.5\t0.5\t1\na\t0.5\t1\t0.5\nb\t1\t0.5\t0.5\n");
        var r=run(0,"gls",design,"--covariance",covariance,"--contrasts",weights());
        assertEquals(2,Double.parseDouble(result(r)[1]),1e-12);
        // OLS coefficients are 0.5 and 2.5 under compound symmetry.
        assertEquals(5.0/3,Double.parseDouble(result(r)[3]),1e-12);
        assertEquals(Files.readString(r.resolve("results.tsv")), Files.readString(run(0,"effects",
                r.resolve("effects.tsv").toString(),"--covariance",r.resolve("covariance.tsv").toString(),
                "--contrasts",weights()).resolve("results.tsv")));
        run(2,"gls",put("rank","id\ty\tu\tv\na\t0\t1\t1\nb\t4\t1\t1\nc\t5\t1\t1\n"),
                "--covariance",covariance,"--contrasts",weights());
    }

    static final String LOG="""
            * version v1.95.1 Windows
            --reml-est-fix-varcov
            Log-likelihood ratio converged.
            Sampling variance/covariance of the estimates of variance components:
            4 1
            1 3
            Estimates of fixed effects:
            Source Estimate SE
            mean 2 3
            X_2 -1 2
            Variance-covariance matrix of the estimated fixed effects:
            9 -3
            -3 4
            Summary result of REML analysis has been saved in the file [result.hsq].
            Analysis finished at 12
            """;
    String terms() throws IOException { return put("map","source\tterm\nmean\tu\nX_2\tv\n"); }
    String hsq() throws IOException { return put("hsq","Fix_eff SE\n2 3\n-1 2\n"); }

    @Test void separateFixedAndVarianceComponentBlocks() throws IOException {
        var r=run(0,"log",put("log",LOG),"--hsq",hsq(),"--terms",terms(),"--contrasts",weights());
        assertEquals(19,Double.parseDouble(result(r)[3]),1e-12);
        for (String l:List.of(LOG+LOG,LOG.replace("Analysis finished","Interrupted"),
                LOG.replace("9 -3","8 -3"),LOG.replace("X_2","X_3"),LOG.replace("Variance-covariance","Other"),
                LOG.replace("converged","failed"),LOG.replace("-3 4","-3 4 2"),LOG.replace("1.95.1","1.94.1")))
            run(2,"log",put("log",l),"--hsq",hsq(),"--terms",terms(),"--contrasts",weights());
        run(2,"log",put("log",LOG),"--hsq",put("wrong","Fix_eff SE\n2 3\n0 2\n"),"--terms",terms(),"--contrasts",weights());
    }

    @Test void onlyAnExplicitSubsetCanOmitAnUnresolvableNuisanceVariance() throws IOException {
        String log=put("log",LOG.replace("X_2 -1 2","X_2 -1 2\nX_3 0.1 0.0001")
                .replace("9 -3\n-3 4","9 -3 0\n-3 4 0\n0 0 0"));
        String h=put("hsq","Fix_eff SE\n2 3\n-1 2\n0.1 0.0001\n");
        String map="source\tterm\tinclude\nmean\tu\t1\nX_2\tv\t1\nX_3\tage2\t";
        run(2,"log",log,"--hsq",h,"--terms",put("map",map+"1\n"),"--contrasts",weights());
        var out=run(0,"log",log,"--hsq",h,"--terms",put("map",map+"0\n"),"--contrasts",weights());
        assertEquals(19,Double.parseDouble(result(out)[3]),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Explicit term subset"));
    }

    @Test void pointsNeverInventPrecision() throws IOException {
        var data=put("points","id\tbeta_within\tbeta_between\tmean_size\tlambda\nY\t2\t-1\t2\t1\n");
        var out=run(0,"points",data);
        assertEquals(1.25,Double.parseDouble(result(out)[4]),1e-12);
        assertEquals("id\tmean_size\tlambda\tc\testimate",Files.readAllLines(out.resolve("results.tsv")).get(0));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Point estimates only"));
        run(2,"family",data);
        run(2,"points",put("dup",Files.readString(Path.of(data))+"Y\t1\t2\t2\t0\n"));
    }

    @Test void missingAndWrongRuntimeSkipWithoutFallback() throws IOException {
        run(3,"reml",effects(),"--contrasts",weights());
        run(3,"reml",effects(),"--contrasts",weights(),"--gcta",dir.resolve("absent").toString());
        run(3,"reml",effects(),"--contrasts",weights(),"--gcta",terms());
    }
}
