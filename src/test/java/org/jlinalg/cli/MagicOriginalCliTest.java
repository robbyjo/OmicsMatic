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

class MagicOriginalCliTest {
    @TempDir Path dir;
    private int run(String id,String... more) throws Exception {
        Path x=Files.writeString(dir.resolve("x.tsv"),"cell\tg1\tg2\na\t3\t1\nb\t0\t4\n");
        var args=new ArrayList<>(List.of("--expression",x.toString(),"--out",dir.resolve(id).toString()));
        args.addAll(List.of(more));
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return MagicOriginalCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    @Test void validatesMatrixAndUpstreamParameters() throws Exception {
        assertEquals(2,run("version","--version","2.0.0"));
        assertEquals(2,run("t","--t","0"));
        assertEquals(2,run("pca","--n-pca","-1"));
        assertEquals(2,run("knn","--knn","0"));
        assertEquals(2,run("decay","--decay","NaN"));
        assertEquals(2,run("engine","--solver","fast"));
        assertEquals(2,run("both","--h5ad","also.h5ad"));
        assertEquals(2,run("layer","--layer","counts"));
    }
    @Test void missingRuntimeHasRecoveryAndNoImputedTable() throws Exception {
        assertEquals(3,run("absent","--python",dir.resolve("absent-python").toString()));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(dir.resolve("absent/imputed.tsv")));
        assertTrue(Files.exists(dir.resolve("x.tsv")));
    }
    @Test void helpAndEmbeddedSourceDescribeAndCallRealEngine() throws Exception {
        var bytes=new ByteArrayOutputStream();
        try(var out=new PrintStream(bytes)) { assertEquals(0,MagicOriginalCli.run(new String[]{"--help"},out,out)); }
        assertTrue(bytes.toString().contains("--export-graph"));
        try(var stream=getClass().getResourceAsStream("/org/jlinalg/cli/magic/original.py")) {
            assertNotNull(stream);
            String script=new String(stream.readAllBytes(),StandardCharsets.UTF_8);
            assertTrue(script.contains("op.fit_transform(data,genes=selected)"));
            assertTrue(script.contains("operator.graph.K"));
            assertTrue(script.contains("operator.diff_op"));
        }
    }
}
