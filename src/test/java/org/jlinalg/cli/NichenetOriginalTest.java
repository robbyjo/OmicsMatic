package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NichenetOriginalTest {
    @TempDir Path tmp;
    private int run(String... args) {
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) {return NichenetOriginal.run(args,sink,sink);}
    }
    @Test void usageIdentifiesScientificInputsAndLinks() {
        var bytes=new ByteArrayOutputStream();try(var out=new PrintStream(bytes)){
            assertEquals(0,NichenetOriginal.run(new String[]{"--help"},out,out));}
        assertTrue(bytes.toString().contains("Matrix rows are target genes"));assertTrue(bytes.toString().contains("lr_sig"));
    }
    @Test void invalidSettingsAndPartialReceptorNetworkFail() throws Exception {
        for(String[] a:new String[][]{{"--rank-by","pvalue"},{"--top-targets","0"},{"--release","master"},{"--receptors","x"}}){
            Path d=tmp.resolve(a[0].substring(2));assertEquals(2,run(a[0],a[1],"--out",d.toString()));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("FAIL2"));assertFalse(Files.exists(d.resolve("activities.tsv")));
        }
    }
    @Test void missingExternalFilesAndRuntimeSkipWithActions() throws Exception {
        for(String key:new String[]{"model","rscript","r-library"}){
            Path d=tmp.resolve(key);assertEquals(3,run("--"+key,tmp.resolve("gone").toString(),"--out",d.toString()));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("--"+key));assertFalse(Files.exists(d.resolve("original.rds")));
        }
    }
}
