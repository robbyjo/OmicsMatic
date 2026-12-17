/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class CohortBurdenCliTest {
    @TempDir Path tmp;
    static final String INPUT = "gene\ts_obs\tn_exp\n";
    static final String NULL = "gene\tscore\tweight\n";
    static final String SIMPLE = NULL+"g\t-0.1\t1\nBACKGROUND\t-0.1\t3\n";
    static final String FLAGS = "gene\tmin_score\tukbb_flag\tpathogenic_flag\tconstraint_flag\tknown";
    static final String REVIEW = FLAGS+"\tcollapse_pvalue\n";

    private Path run(int code,String op,String data,String... options) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"case");
        Path input = dir.resolve("input.tsv"), out = dir.resolve("result");
        if (data!=null) Files.writeString(input,data);
        var args = new ArrayList<>(List.of(op,"--input",input.toString(),"--out",out.toString()));
        for (int i=0;i<options.length;i+=2) {
            args.add("--"+options[i]);
            args.add(options[i].equals("null") ? Files.writeString(dir.resolve("null.tsv"),options[i+1]).toString() : options[i+1]);
        }
        var log = new ByteArrayOutputStream();
        var ps = new PrintStream(log);
        assertEquals(code,CohortBurdenCli.run(args.toArray(String[]::new),ps,ps),log::toString);
        if (code!=0) {
            assertTrue(log.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
            try (var stream = Files.list(out)) { assertEquals(3,stream.count()); }
        }
        return out;
    }

    private Path exact(int code,String input,String histogram) throws IOException {
        return run(code,"collapse",INPUT+input,"method","exact","null",histogram);
    }
    private double first(Path output) throws IOException {
        return Double.parseDouble(Files.readAllLines(output.resolve("collapse.tsv")).get(1).split("\t")[1]);
    }

    @Test void decimalTiesCount() throws IOException {
        assertEquals(1-5*Math.exp(-2),first(exact(0,"g\t-0.3\t2\n",SIMPLE)),2e-14);
    }
    @Test void twoConditionalTails() throws IOException {
        String h = NULL+"g\t-1\t1\ng\t0\t1\nBACKGROUND\t-1\t1\nBACKGROUND\t0\t3\n";
        double p = 1-Math.exp(-.5)-Math.exp(-.25)+Math.exp(-.625);
        assertEquals(p,first(exact(0,"g\t-1\t1\n",h)),2e-14);
    }
    @Test void degenerateZero() throws IOException {
        assertEquals(1,first(exact(0,"g\t0\t0\n",SIMPLE)));
        assertEquals(0,first(exact(0,"g\t-0.1\t0\n",SIMPLE)));
        assertEquals(0,first(exact(0,"g\t-0.1\t1\n",SIMPLE.replace("-0.1","0"))));
    }
    @Test void largeMean() throws IOException {
        assertEquals(.5042052441802155,first(exact(0,"g\t-100\t1000\n",SIMPLE)),1e-12);
    }
    @Test void deterministicSimulation() throws IOException {
        String h = NULL+"g\t-1\t1\ng\t0\t1\nBACKGROUND\t-1\t1\nBACKGROUND\t0\t3\n";
        String reversed = NULL+"BACKGROUND\t0\t3\nBACKGROUND\t-1\t1\ng\t0\t1\ng\t-1\t1\n";
        String s = INPUT+"g\t-1\t1\n";
        Path a = run(0,"collapse",s,"null",h,"method","simulate","seed","42");
        Path b = run(0,"collapse",s,"null",reversed,"method","simulate","seed","42");
        assertEquals(first(a),first(b));
        assertEquals(first(exact(0,"g\t-1\t1\n",h)),first(a),.01);
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("Monte Carlo"));
    }
    @Test void join() throws IOException {
        var src = exact(0,"g\t-0.1\t0.001\n",SIMPLE).resolve("collapse.tsv");
        var out = run(0,"review",FLAGS+"\ng\t-5.056\t0\t0\t0\t1\n","missing","published","p-values",src.toString());
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("g\tYES\tNO\tYES\tNO\tYES\tNO\n"));
    }
    @Test void cutoffsAndFlags() throws IOException {
        String s = REVIEW+"g\t-5.056\t0\t1\t0\t0\tNA\nx\t-5.055\t0\t0\t0\t0\t"+(.05/18395)+"\n"
                +"y\tNA\t0\t0\t0\tNA\t0\nz\tNA\tNA\t0\t0\t1\tNA\n";
        var out = run(0,"review",s,"missing","published");
        String a = Files.readString(out.resolve("decisions.tsv"));
        assertTrue(a.contains("g\tYES\tNO\tYES\tYES\tNO\tNO\n"));
        assertTrue(a.contains("x\tNO\tNO\tNO\tNO\tNO\tNO\n"));
        assertTrue(a.contains("y\tNO\tYES\tYES\tNO\tYES\tNA\n"));
        assertTrue(a.contains("z\tNO\tNO\tNO\tNA\tNO\tNO\n"));
        var b = run(0,"review",s,"missing","unknown");
        assertTrue(Files.readString(b.resolve("decisions.tsv")).contains("z\tNA\tNA\tNA\tNA\tNA\tNO\n"));
    }
    @Test void missingSource() throws IOException { run(3,"review",null,"missing","published"); }
    @Test void missingHistogram() throws IOException { exact(2,"g\t0\t1\n",NULL+"g\t0\t1\n"); }
    @Test void duplicateBin() throws IOException { exact(2,"g\t0\t1\n",SIMPLE+"g\t-0.100\t1\n"); }
    @Test void repeatedGene() throws IOException { exact(2,"g\t0\t1\ng\t0\t2\n",SIMPLE); }
    @Test void unknownHistogram() throws IOException { exact(2,"g\t0\t1\n",SIMPLE+"other\t-1\t1\n"); }
    @Test void invalidMean() throws IOException { exact(2,"g\t0\t-0.1\n",SIMPLE); }
    @Test void invalidScore() throws IOException { exact(2,"g\t1\t1\n",SIMPLE); }
    @Test void zeroWeight() throws IOException { exact(2,"g\t0\t1\n",NULL+"g\t0\t0\nBACKGROUND\t-1\t1\n"); }
    @Test void overflowGrid() throws IOException { exact(2,"g\t-1e-20\t1\n",SIMPLE); }
    @Test void invalidFlag() throws IOException {
        run(2,"review",REVIEW+"g\t0\t1\tA\t0\t0\t0\n","missing","published");
    }
    @Test void conflictingSources() throws IOException {
        var src = exact(0,"g\t0\t1\n",SIMPLE).resolve("collapse.tsv");
        run(2,"review",REVIEW+"g\t-6\t0\t0\t0\t0\t0\n","missing","published","p-values",src.toString());
    }
    @ParameterizedTest @ValueSource(strings={"-0.1","1.1","NaN","Infinity","1e-500",""})
    void invalidP(String p) throws IOException {
        run(2,"review",REVIEW+"g\t0\t0\t0\t1\t1\t"+p+"\n","missing","unknown");
    }
}
