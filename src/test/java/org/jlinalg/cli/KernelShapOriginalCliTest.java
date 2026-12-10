/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class KernelShapOriginalCliTest {
    @TempDir Path root;
    private int run(String dir, List<String> options, String... extra) throws Exception {
        var args=new ArrayList<>(options);args.addAll(List.of(extra));args.addAll(List.of("--out",root.resolve(dir).toString()));
        try(var s=new PrintStream(new ByteArrayOutputStream())) { return KernelShapOriginalCli.run(args.toArray(String[]::new),s,s); }
    }
    private List<String> inputs() throws Exception {
        Path model=Files.writeString(root.resolve("coef.tsv"),"feature\trisk\n(Intercept)\t-1\nage\t0.4\n");
        Path xy=Files.writeString(root.resolve("data.tsv"),"sample\tage\ns1\t3\ns2\t2\n");
        return List.of("--model",model.toString(),"--data",xy.toString(),"--background",xy.toString());
    }
    @Test void incompleteLibraryProducesActionableSkipWithoutPredictions() throws Exception {
        assertEquals(3,run("skip",inputs(),"--r-library",root.resolve("missing").toString()));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("skip/shap.tsv")));
    }
    @Test void oddOrUnpairedSamplingCannotLaunchTheOriginal() throws Exception {
        var inputs=inputs();
        assertEquals(2,run("odd",inputs,"--m","5"));
        assertEquals(2,run("unpaired",inputs,"--paired","false"));
        assertTrue(Files.readString(root.resolve("unpaired/WARNINGS.md")).contains("complementary pairs"));
    }
    @Test void modelSpecificFlagsMustMatchTheSelectedInput() throws Exception {
        var inputs=inputs();
        assertEquals(2,run("mixed",inputs,"--model-rds","model.rds"));
        assertEquals(2,run("lambda",inputs,"--lambda","lambda.min"));
        assertEquals(2,run("scale",List.of("--model-rds","model.rds","--link","identity")));
        assertEquals(2,run("bad-lambda",List.of("--model-rds","model.rds","--lambda","arbitrary")));
    }
    @Test void invalidSamplingOptionsAreDiagnosed() throws Exception {
        var inputs=inputs();
        assertEquals(2,run("tol",inputs,"--tol","0"));
        assertEquals(2,run("degree",inputs,"--method","sampling","--hybrid-degree","1"));
        assertEquals(2,run("seed",inputs,"--seed","-1"));
    }
    @Test void packageResourceAndHelpExposeOriginalPredictorControls() throws Exception {
        try(var script=KernelShapOriginalCliTest.class.getResourceAsStream("/org/jlinalg/cli/kernelshap/original.R")) {
            assertNotNull(script);
            String source=new String(script.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
            assertTrue(source.contains("do.call(kernelshap::kernelshap, params)"));
            assertTrue(source.contains("s = lambda, type = predict_type"));
        }
        assertTrue(KernelShapOriginalCli.HELP.contains("lambda.min"));
    }
}
