package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SpageOriginalTest {
    @TempDir Path temp;
    @Test void helpDescribesMatrixAndHoldout() {
        var out=new ByteArrayOutputStream();
        assertEquals(0,SpageOriginal.run("original",new String[]{"--help"},new PrintStream(out),System.err));
        assertTrue(out.toString().contains("cells in rows"));
        assertTrue(out.toString().contains("50 reference cells"));
        assertTrue(out.toString().contains("leave-one-out"));
    }
    @Test void missingSourceAndReferenceProduceActionableSkips() throws Exception {
        Path matrix=Files.writeString(temp.resolve("matrix.tsv"),"cell_id\tgene\na\t1\n");
        Path first=temp.resolve("first"),second=temp.resolve("second");
        assertEquals(3,SpageOriginal.run("original",new String[]{"--spatial",matrix.toString(),"--reference",temp.resolve("absent.tsv").toString(),
            "--out",first.toString()},System.out,System.err));
        assertTrue(Files.readString(first.resolve("WARNINGS.md")).contains("--reference"));
        assertEquals(3,SpageOriginal.run("original",new String[]{"--spatial",matrix.toString(),"--reference",matrix.toString(),
            "--source",temp.resolve("missing-checkout").toString(),"--out",second.toString()},System.out,System.err));
        assertTrue(Files.readString(second.resolve("WARNINGS.md")).contains("--source"));
        assertFalse(Files.exists(second.resolve("predictions.tsv")));
    }
    @Test void invalidModeReleaseAndPvFailBeforeCallingPython() throws Exception {
        for(String[] opt:new String[][]{{"--mode","random"},{"--release","HEAD"},{"--n-pv","0"}}) {
            var out=temp.resolve(opt[0].substring(2));
            assertEquals(2,SpageOriginal.run("original",new String[]{opt[0],opt[1],"--out",out.toString()},System.out,System.err));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
        }
    }
    @Test void reportsNumericalWarningsWithoutExposingLocalLogDetails() throws Exception {
        var log = temp.resolve("caller.log");
        Files.writeString(log, "principal_vectors.py:165: RuntimeWarning: invalid value encountered in arccos\n"
            + "main.py:12: RuntimeWarning: example-cell-private-detail\n"
            + "optional.py:99: DeprecationWarning: deprecated argument\n");
        var notes = new java.util.ArrayList<String>();
        SpageOriginal.appendRuntimeWarnings(log, notes);
        assertEquals(2, notes.size());
        assertTrue(notes.get(0).contains("1 undefined"));
        assertTrue(notes.get(1).contains("1 additional"));
        assertFalse(notes.toString().contains("example-cell-private-detail"));
    }
    @Test void rejectsExplicitSeedAlongsideRandomState() throws Exception {
        var output = temp.resolve("ambiguous-random-state");
        assertEquals(2, SpageOriginal.run("original",new String[]{"--seed","0","--rng-state","state.json",
            "--out",output.toString()},System.out,System.err));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Choose one"));
    }
}
