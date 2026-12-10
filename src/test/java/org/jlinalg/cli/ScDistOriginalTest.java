/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScDistOriginalTest {
    @TempDir Path root;
    private int run(boolean compare,String output,String... extra) throws Exception {
        Path expr = root.resolve("e.tsv"), meta = root.resolve("m.tsv");
        Files.writeString(expr,"gene\tc1\tc2\na\t2\t3\nb\t3\t4\n");
        Files.writeString(meta,"cell\tarm\tclass\nc2\tcase\tA\nc1\tcontrol\tA\n");
        var args = new ArrayList<>(List.of("--expression",expr.toString(),"--metadata",meta.toString(),
                "--condition","arm","--clusters","class","--out",root.resolve(output).toString()));
        args.addAll(List.of(extra));
        try(var stream = new PrintStream(new ByteArrayOutputStream())) {
            return compare ? ScDistOriginal.runComparison(args.toArray(String[]::new),stream,stream)
                    : ScDistOriginal.run(args.toArray(String[]::new),stream,stream);
        }
    }
    @Test void fitAndComparisonHelpDescribeTheirProducts() {
        var bytes = new ByteArrayOutputStream();
        var p = new PrintStream(bytes);
        assertEquals(0,ScDistOriginal.run(new String[]{"--help"},p,p));
        assertTrue(bytes.toString().contains("fit.rds"));
        bytes.reset();
        assertEquals(0,ScDistOriginal.runComparison(new String[]{"--help"},p,p));
        assertTrue(bytes.toString().contains("comparison-status.tsv"));
    }
    @Test void releasePcsAndEffectOptionsGiveActionableInputFailures() throws Exception {
        assertEquals(2,run(false,"release","--version","1.2.0"));
        assertEquals(2,run(false,"dimension","--pcs","0"));
        assertEquals(2,run(false,"both-inputs","--expression-rds",root.resolve("unused.rds").toString()));
        assertEquals(2,run(false,"numeric","--condition-type","numeric","--reference","control"));
        assertEquals(2,run(false,"scale","--truncate","maybe"));
        assertEquals(2,run(false,"duplicate","--loadings","true","--export-loadings","false"));
        assertEquals(2,run(true,"compare","--export-loadings","true"));
        assertTrue(Files.readString(root.resolve("compare/WARNINGS.md")).contains("fit-original"));
        assertFalse(Files.exists(root.resolve("compare/comparison.rds")));
    }
    @Test void absentInterpreterOrLibraryNamesInstallationAndPreservesInputs() throws Exception {
        assertEquals(3,run(false,"lib","--r-library",root.resolve("absent").toString()));
        assertEquals(3,run(true,"r","--rscript",root.resolve("absent-R").toString()));
        assertTrue(Files.readString(root.resolve("lib/WARNINGS.md")).contains("runtime_install.py"));
        assertTrue(Files.isRegularFile(root.resolve("e.tsv")));
        assertFalse(Files.exists(root.resolve("lib/results.tsv")));
    }
    @Test void packagedBridgeDelegatesToUpstreamAndExportsItsPcFits() throws Exception {
        try(var source = getClass().getResourceAsStream("/org/jlinalg/cli/scdist/original.R")) {
            assertNotNull(source);
            var body = new String(source.readAllBytes(), StandardCharsets.UTF_8);
            assertTrue(body.contains("do.call(scDist::scDist,spec$args)"));
            assertTrue(body.contains("beta=v$beta,se=v$beta_sd,df=v$dfs"));
            assertTrue(body.contains("run_comparison(spec,dir)"));
        }
    }
}
