package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TissueOriginalTest {
    @TempDir Path temp;
    private int invoke(Path out,String... flags) {
        var a=new ArrayList<>(List.of(flags));a.add("--out");a.add(out.toString());
        return TissueOriginal.run("original",a.toArray(String[]::new),System.out,System.err);
    }
    @Test void helpDocumentsHeldOutInputsAndProducts() {
        var buf=new ByteArrayOutputStream();
        assertEquals(0,TissueOriginal.run("original",new String[]{"--help"},new PrintStream(buf),System.err));
        assertTrue(buf.toString().contains("--graph"));assertTrue(buf.toString().contains("held-out"));
        assertTrue(buf.toString().contains("lower.tsv"));
    }
    @Test void invalidGraphChoiceAndWrongReleaseFlagsFail() throws Exception {
        var a=temp.resolve("ambiguous");assertEquals(2,invoke(a,"--graph","g","--coordinates","xy"));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("exactly one"));
        var b=temp.resolve("weight");assertEquals(2,invoke(b,"--graph","g","--release","p009","--weight-n-pc","15"));
        assertTrue(Files.readString(b.resolve("WARNINGS.md")).contains("1.0.1"));
        var c=temp.resolve("comparison");assertEquals(2,invoke(c,"--coordinates","xy","--conditions","c"));
        assertTrue(Files.readString(c.resolve("WARNINGS.md")).contains("--group2"));
    }
    @Test void missingRuntimeAndMissingInputsProduceActionableSkips() throws Exception {
        var a=temp.resolve("runtime");assertEquals(3,invoke(a,"--coordinates","xy","--python",temp.resolve("absent").toString()));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("--python"));
        var b=temp.resolve("input");assertEquals(3,invoke(b,"--coordinates","xy","--observed",temp.resolve("missing.tsv").toString()));
        assertTrue(Files.readString(b.resolve("WARNINGS.md")).contains("--observed"));assertFalse(Files.exists(b.resolve("lower.tsv")));
    }
}
