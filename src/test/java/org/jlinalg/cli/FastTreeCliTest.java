/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FastTreeCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    private int run(String... args) {
        try (var log=new PrintStream(messages)) {return JLinAlgCli.run(args,log,log);}
    }

    @Test void buildsOriginalModelCommandsWithoutUnrequestedSeedOrModelOverrides() throws Exception {
        Path exe=Path.of("FastTree"), aligned=Path.of("aligned.fa");
        var def=FastTreeCli.Settings.from(Map.of());
        assertEquals("2.1.11",def.version());
        assertEquals(List.of("FastTree","aligned.fa"),def.command(exe,aligned));
        var study=FastTreeCli.Settings.from(Map.of("model","jtt","gamma","true","version","2.1.10"));
        assertEquals(List.of("FastTree","-gamma","aligned.fa"),study.command(exe,aligned));
        var nt=FastTreeCli.Settings.from(Map.of("type","nucleotide","model","gtr","seed","42"));
        assertEquals(List.of("FastTree","-nt","-gtr","-seed","42","aligned.fa"),nt.command(exe,aligned));
        assertThrows(Exception.class,()->FastTreeCli.Settings.from(Map.of("type","protein","model","gtr")));
    }

    @Test void recordsActionableMissingRuntimeAndNeverAdmitsTree() throws Exception {
        Path source=Files.writeString(dir.resolve("input.fa"),">a\nAAAC\n>b\nAACC\n");
        Path dest=dir.resolve("run");
        assertEquals(3,run("fasttree","infer","--alignment",source.toString(),"--executable",
            dir.resolve("missing").toString(),"--gamma","--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(dest.resolve("manifest.yaml")).contains("skipped"));
        assertFalse(Files.exists(dest.resolve("results")));
        assertTrue(messages.toString().contains("--executable"));
    }

    @Test void invalidRequestAndMissingInputAreDistinguished() throws Exception {
        Path missing=dir.resolve("missing.fa"),out=dir.resolve("bad");
        assertEquals(2,run("fasttree","infer","--alignment",missing.toString(),"--out",out.toString(),
            "--type","nucleotide","--model","lg"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("does not apply"));
        assertEquals(3,run("fasttree","infer","--alignment",missing.toString(),"--out",dir.resolve("skip").toString()));
        assertEquals(2,run("fasttree","infer","--alignment",missing.toString(),"--alignment","again","--out",dir.resolve("unused").toString()));
        assertFalse(Files.exists(dir.resolve("unused")));
    }

    @Test void neverOverwritesAnExistingResult() throws Exception {
        Path f=Files.writeString(dir.resolve("keep"),"retained\n");
        assertEquals(2,run("fasttree","infer","--alignment","absent","--out",dir.toString()));
        assertEquals("retained\n",Files.readString(f));
        assertEquals(0,run("fasttree","infer","--help"));
    }
}
