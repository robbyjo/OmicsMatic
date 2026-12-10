/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class KernelShapNativeCliTest {
    @TempDir Path dir;

    @Test void seededRCoalitionSizeTiesAndOrderedComplementMasks() {
        String[][] expected = {
            {"01101001","01110100","11111110","10010110","10001011","00000001"},
            {"01101001","01110100","10010000","10010110","10001011","01101111"},
            {"01101001","01110100","10011000","10010110","10001011","01100111"}
        };
        for (int degree = 0; degree <= 2; degree++) {
            var draw = new KernelShapSampler(42).draw(8,6,degree);
            for (int i = 0; i < draw.length; i++) {
                StringBuilder s = new StringBuilder();
                for (boolean b : draw[i]) s.append(b ? '1' : '0');
                assertEquals(expected[degree][i],s.toString());
            }
        }
    }

    @Test void exactCoalitionsForInteractionAndSecondOutput() throws Exception {
        Files.writeString(dir.resolve("names"),"a\nb\nc\n");
        StringBuilder v = new StringBuilder("sample\tmask\tq\tr\n");
        for (int i = 0; i < 8; i++) {
            int a = i/4, b = (i/2)%2, c = i%2;
            v.append("s\t").append(a).append(b).append(c).append("\t").append(8+2*a+6*a*b*c)
                .append("\t").append(1-4*b*c).append("\n");
        }
        Files.writeString(dir.resolve("v"),v);
        assertEquals(0,run("--features","names","--coalitions","v","--out","res"));
        var lines = Files.readAllLines(dir.resolve("res/shap.tsv"));
        double[] expected = {4,2,2,0,-2,-2};
        for (int i = 0; i < 6; i++) {
            var f = lines.get(i+1).split("\t");
            assertEquals(expected[i],Double.parseDouble(f[3]),1e-12);
            assertEquals("NA",f[4]);
        }
        assertTrue(Files.readString(dir.resolve("res/diagnostics.tsv")).contains("s\t0\ttrue"));
    }

    @Test void weightedMarginsAndProbabilityOnReorderedBackground() throws Exception {
        Files.writeString(dir.resolve("model"),"feature\tlogodds\ny\t2\n(Intercept)\t0\nx\t1\n");
        Files.writeString(dir.resolve("X"),"sample\tx\ty\ns\t3\t1\n");
        Files.writeString(dir.resolve("bg"),"sample\ty\tx\nb1\t0\t1\nb2\t1\t-1\n");
        Files.writeString(dir.resolve("w"),"sample\tweight\nb2\t3\nb1\t1\n");
        for (String link : List.of("identity","logit")) {
            assertEquals(0,run("--model","model","--link",link,"--data","X","--background","bg","--weights","w","--out",link));
            String[] pred = Files.readAllLines(dir.resolve(link+"/predictions.tsv")).get(1).split("\t");
            assertEquals(link.equals("identity") ? 5 : 1/(1+Math.exp(-5)),Double.parseDouble(pred[2]),1e-14);
            assertEquals(link.equals("identity") ? 1 : 1/(1+Math.exp(-1)),Double.parseDouble(pred[3]),1e-14);
        }
    }

    @Test void singularDesignAndSingleIterationUncertaintyStayVisible() throws Exception {
        Files.writeString(dir.resolve("X"),"sample\ta\tb\tc\td\ns\t1\t2\t3\t4\n");
        Files.writeString(dir.resolve("bg"),"sample\ta\tb\tc\td\nb\t0\t0\t0\t0\n");
        Files.writeString(dir.resolve("model"),"feature\tf\n(Intercept)\t0\na\t1\nb\t-1\nc\t-2\nd\t2\n");
        String[] prefix = {"--model","model","--data","X","--background","bg","--link","logit"};
        var first = new ArrayList<>(List.of(prefix));
        first.addAll(List.of("--method","sampling","--m","2","--max-iter","1","--out","failed"));
        assertEquals(2,run(first.toArray(String[]::new)));
        assertFalse(Files.exists(dir.resolve("failed/shap.tsv")));
        assertTrue(Files.readString(dir.resolve("failed/WARNINGS.md")).contains("Singular coalition design"));
        var one = new ArrayList<>(List.of(prefix));
        one.addAll(List.of("--method","hybrid","--hybrid-degree","1","--m","8","--max-iter","1","--out","partial"));
        assertEquals(0,run(one.toArray(String[]::new)));
        assertTrue(Files.readString(dir.resolve("partial/diagnostics.tsv")).contains("s\t1\tfalse"));
        assertTrue(Files.readAllLines(dir.resolve("partial/shap.tsv")).subList(1,5).stream().allMatch(s -> s.endsWith("\tNA")));
    }

    private int run(String... args) {
        for (int i = 0; i < args.length; i+=2)
            if (List.of("--features","--model","--data","--background","--weights","--coalitions","--out").contains(args[i]))
                args[i+1] = dir.resolve(args[i+1]).toString();
        return KernelShapNativeCli.run(args,System.out,System.err);
    }
}
