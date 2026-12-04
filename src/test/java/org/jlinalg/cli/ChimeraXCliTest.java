package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ChimeraXCliTest {
    @TempDir Path dir;

    @Test void unavailableLicensedRuntimeLeavesWarningAndNoPublishedScene() throws Exception {
        Path structure=dir.resolve("input.pdb"),output=dir.resolve("scene");
        Files.writeString(structure,"END\n");
        int code=ChimeraXCli.run(new String[]{"--method","scene","--structure",structure.toString(),
                "--executable",dir.resolve("missing").toString(),"--out",output.toString()},System.out,System.err);
        assertEquals(3,code);
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("SKIPPED"));
        assertFalse(Files.exists(output.resolve("results")));
    }
    @Test void requiresMapForContourAndRejectsExecutableFileTypes() throws Exception {
        Path other=dir.resolve("input.py");Files.writeString(other,"pass\n");
        assertEquals(2,ChimeraXCli.run(new String[]{"--method","scene","--structure",other.toString(),
                "--out",dir.resolve("wrong").toString()},System.out,System.err));
        assertEquals(2,ChimeraXCli.run(new String[]{"--method","scene","--level","1","--out",dir.resolve("no-map").toString()},
                System.out,System.err));
    }
}
