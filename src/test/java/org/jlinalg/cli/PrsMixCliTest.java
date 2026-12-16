/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PrsMixCliTest {
    @TempDir Path tmp;
    private static final String SCREEN = "score\ttrait\tpower\tp\n"
            + "a\tX\t.99\t.05\nb\tY\t.96\t.01\nc\tZ\t.95\t.01\n";
    private static final String EFFECTS = "variant\teffect_allele\tother_allele\tscore\tbeta\n"
            + "v1\tA\tT\ta\t1\nv1\tA\tT\tb\t-.25\nv2\tG\tC\tb\t.7\nv3\tA\tC\tc\t2\n";

    private static String data(boolean binary, boolean reverseTest) {
        StringBuilder b = new StringBuilder("sample_id\tfold\tresponse\tb\tc\tage\ta\n");
        Random rnd = new Random(773);
        for (int i = 0; i < 120; i++) {
            int fold = i < 100 ? i % 5 + 1 : 0;
            double a = rnd.nextGaussian(), x = rnd.nextGaussian(), age = rnd.nextGaussian();
            double y = 1.3*a - .4*x + .2*age + rnd.nextGaussian();
            if (fold == 0 && reverseTest) y = -y;
            if (binary) y = y > 0 ? 1 : 0;
            b.append("s").append(i).append("\t").append(fold).append("\t").append(y)
                    .append("\t").append(x).append("\t0\t").append(age).append("\t").append(a).append("\n");
        }
        return b.toString();
    }

    private Path invoke(String input, String screen, String effects, String family, String mode, int code) throws Exception {
        Path root = Files.createTempDirectory(tmp,"trial"), dir = root.resolve("out");
        if (input != null) Files.writeString(root.resolve("samples"),input);
        Files.writeString(root.resolve("screen"),screen);
        Files.writeString(root.resolve("effects"),effects);
        var args = new String[]{"combine","--input",root.resolve("samples").toString(),
                "--screen",root.resolve("screen").toString(),"--target","X","--mode",mode,"--family",family,
                "--covariates","age","--lambdas","0.2,0.05,0.01","--alpha",".5",
                "--effects",root.resolve("effects").toString(),"--out",dir.toString()};
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,PrsMixCli.run(args,log,log),bytes::toString);
        }
        assertTrue(Files.isRegularFile(dir.resolve("WARNINGS.md")));
        if (code != 0) {
            assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String file : List.of("weights","heldout","cv","screen","fit","variants"))
                assertFalse(Files.exists(dir.resolve(file+".tsv")));
        }
        return dir;
    }

    @Test void adjustsMixingWeightsAndReconstructsSparseAlleleEffects() throws Exception {
        var d = invoke(data(false,false),SCREEN,EFFECTS,"gaussian","plus",0);
        var w = Files.readAllLines(d.resolve("weights.tsv"));
        assertEquals(4,w.size());
        assertTrue(w.get(1).startsWith("a\tscore\t"));
        assertTrue(w.get(2).startsWith("b\tscore\t"));
        assertTrue(w.get(3).startsWith("age\tcovariate\t"));
        double a = Double.parseDouble(w.get(1).split("\t")[5]);
        double b = Double.parseDouble(w.get(2).split("\t")[5]);
        assertTrue(a > 0 && b < 0);
        var v = Files.readAllLines(d.resolve("variants.tsv"));
        assertEquals(a-.25*b,Double.parseDouble(v.get(1).split("\t")[3]),1e-12);
        assertEquals(.7*b,Double.parseDouble(v.get(2).split("\t")[3]),1e-12);
        assertEquals(0,Double.parseDouble(v.get(3).split("\t")[3]));
        assertTrue(Files.readString(d.resolve("screen.tsv")).contains("0.95\t0.01\tpower"));
    }

    @Test void independentOutcomesCannotChangeSelectionOrCoefficients() throws Exception {
        var x = invoke(data(true,false),SCREEN,EFFECTS,"binomial","plus",0);
        var y = invoke(data(true,true),SCREEN,EFFECTS,"binomial","plus",0);
        for (String file : List.of("weights","cv","variants"))
            assertEquals(-1,Files.mismatch(x.resolve(file+".tsv"),y.resolve(file+".tsv")));
        var a = Files.readAllLines(x.resolve("heldout.tsv"));
        var b = Files.readAllLines(y.resolve("heldout.tsv"));
        assertEquals(21,a.size());
        for (int i = 1; i < a.size(); i++) {
            var left = a.get(i).split("\t");
            var right = b.get(i).split("\t");
            assertNotEquals(left[1],right[1]);
            assertEquals(left[2],right[2]);
            assertEquals(left[4],right[4]);
        }
    }

    @Test void targetModeAndAucTies() throws Exception {
        var d = invoke(data(false,false),SCREEN,EFFECTS,"gaussian","target",0);
        assertEquals(3,Files.readAllLines(d.resolve("weights.tsv")).size());
        assertTrue(Files.readString(d.resolve("screen.tsv")).contains("other_trait"));
        assertEquals(.875,PrsMixFit.auc(new double[]{0,1,1,0},new double[]{0,1,2,1}));
    }

    @Test void inputProblemsHaveNoAdmittedOutput() throws Exception {
        invoke(null,SCREEN,EFFECTS,"binomial","plus",3);
        String ok = data(true,false);
        for (String text : List.of(ok.replace("s119\t","s4\t"),ok.replace("s0\t1\t","s0\t6\t"),
                ok.replace("s0\t1\t","s0\t1\tNaN"),ok.replace("s1\t2\t","s1\t2\t8"),
                ok.replace("\t0\t","\t1\t"),ok.replace("\tb\tc\t","\td\tc\t")))
            invoke(text,SCREEN,EFFECTS,"binomial","plus",2);
        invoke(ok,SCREEN.replace(".99",".95").replace(".96",".95"),EFFECTS,"binomial","plus",2);
    }

    @Test void lateEffectErrorsWithholdEvenCompletedFits() throws Exception {
        for (String invalid : List.of(EFFECTS+"v1\tA\tT\ta\t1\n",EFFECTS+"v2\tC\tG\ta\t2\n",
                EFFECTS+"v2\tG\tC\td\t2\n",EFFECTS.replace("\tb\t","\ta\t")))
            invoke(data(false,false),SCREEN,invalid,"gaussian","plus",2);
    }
}
