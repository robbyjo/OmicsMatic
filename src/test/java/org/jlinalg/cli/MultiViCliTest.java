/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MultiViCliTest {
    @TempDir Path root;
    private Path result, rna, atac;
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private static final String CELLS="cell_id\trna_row\tatac_row\trna_features\tatac_features\nc2\t1\t2\t7\t6\nc1\t2\t1\t2\t8\n";
    private static final String MEAN="cell_id\tz1\tz2\nc2\t1\t-3.1\nc1\t0\t0.003\n";
    private static final String VAR="cell_id\tz1\tz2\nc2\t1\t3.1\nc1\t0.9\t0.003\n";

    @BeforeEach void fixture() throws IOException {
        result=root.resolve("new");
        rna=Files.writeString(root.resolve("rna"),"RNA");
        atac=Files.writeString(root.resolve("atac"),"ATAC");
        table("cells",CELLS);
        table("joint",MEAN);
        table("variance",VAR);
        table("history","epoch\tloss\n1\t14\n2\t8.3\n");
    }
    private void table(String key,String val) throws IOException { Files.writeString(root.resolve(key+".tsv"),val); }
    private int invoke(String... args) {
        var stream=new PrintStream(log);
        return MultiViCli.run(args,stream,stream);
    }
    private int fit(String... extra) {
        var args=new ArrayList<>(List.of("embed","--rna",rna.toString(),"--atac",atac.toString(),
                "--epochs","2","--latent","2","--out",result.toString()));
        Collections.addAll(args,extra);
        return invoke(args.toArray(String[]::new));
    }
    private void failed(int code,String... extra) throws IOException {
        assertEquals(code,fit(extra),log::toString);
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertFalse(Files.exists(result.resolve("joint.tsv")));
        assertFalse(Files.exists(result.resolve("variance.tsv")));
    }
    @Test void explainsBothModalities() { assertEquals(0,invoke("--help"));assertTrue(log.toString().contains("--atac")); }
    @Test void acceptsPairedPermutation() throws IOException { assertEquals(2,MultiViCli.audit(root,2,2)); }
    @Test void seedBounds() throws IOException {
        assertEquals(0,MultiViCli.seed("0"));
        assertEquals(Integer.MAX_VALUE,MultiViCli.seed("2147483647"));
        assertThrows(IOException.class,()->MultiViCli.seed("2147483648"));
    }
    @Test void missingCounts() throws IOException { Files.delete(atac);failed(3); }
    @Test void missingRuntime() throws IOException { failed(3,"--python",root.resolve("missing").toString()); }
    @Test void refuseSameCounts() throws IOException { Files.writeString(atac,"RNA");failed(2); }
    @Test void badAlignment() throws IOException { failed(2,"--align","intersect"); }
    @Test void badSeed() throws IOException { failed(2,"--seed","-1"); }
    @Test void preserveResults() throws IOException {
        Files.createDirectory(result);Files.writeString(result.resolve("prior"),"ok");
        assertEquals(2,fit());assertEquals("ok",Files.readString(result.resolve("prior")));
    }
    @Test void mismatchedMean() throws IOException { bad("joint",MEAN.replace("c2","c3")); }
    @Test void mismatchedVarianceOrder() throws IOException { bad("variance",VAR.replace("z1\tz2","z2\tz1")); }
    @Test void extraVector() throws IOException { bad("joint",MEAN+"c3\t1\t1\n"); }
    @Test void nonpositiveVariance() throws IOException { bad("variance",VAR.replace("0.003","0")); }
    @Test void undefinedMean() throws IOException { bad("joint",MEAN.replace("-3.1","NaN")); }
    @Test void invalidAtacPermutation() throws IOException { bad("cells",CELLS.replace("\t2\t7","\t3\t7")); }
    @Test void missingHistory() throws IOException { bad("history","epoch\tloss\n1\t44\n"); }
    @Test void nonfiniteLoss() throws IOException { bad("history","epoch\tloss\n1\t0.6\n2\tInfinity\n"); }
    private void bad(String name,String value) throws IOException {
        table(name,value);assertThrows(IOException.class,()->MultiViCli.audit(root,2,2));
    }
}
