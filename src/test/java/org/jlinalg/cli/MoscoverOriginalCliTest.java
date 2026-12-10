/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MoscoverOriginalCliTest {
    @TempDir Path dir;
    int run(String op,String name,String... flags) throws Exception {
        var args=new ArrayList<>(List.of("--out",dir.resolve(name).toString()));
        args.addAll(List.of(flags));
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return MoscoverOriginalCli.run(op,args.toArray(String[]::new),stream,stream);
        }
    }
    @Test void absentReleaseGivesActionableSkipAndLeavesInput() throws Exception {
        Path scores=Files.writeString(dir.resolve("values.tsv"),"id\tchrY_norm\na\t0.45\n");
        assertEquals(3,run("estimate-original","s","--scores",scores.toString(),"--source-dir",dir.toString()));
        assertTrue(Files.readString(dir.resolve("s/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(dir.resolve("s/estimates.tsv")));
        assertTrue(Files.isRegularFile(scores));
    }
    @Test void checksTheReleaseBeforeLaunchingTheSelectedR() throws Exception {
        Path scores=Files.writeString(dir.resolve("scores"),"id\tchrY_norm\na\t1\n");
        Path scripts=Files.createDirectory(dir.resolve("scripts"));
        Files.writeString(scripts.resolve("6_mLOY_analysis.Rmd"),"changed");
        assertEquals(3,run("estimate-original","wrong","--scores",scores.toString(),"--source-dir",dir.toString()));
        assertTrue(Files.readString(dir.resolve("wrong/WARNINGS.md")).contains("checksum mismatch"));
    }
    @Test void rejectsMissingDataAndMultilineSampleLabels() throws Exception {
        assertEquals(2,run("estimate-original","no","--scores",dir.resolve("absent").toString()));
        Path bed=Files.writeString(dir.resolve("m.bed"),"chrY\t0\t5\t4\n");
        assertEquals(2,run("normalize-original","id","--regions",bed.toString(),"--groups",bed.toString(),"--id","a\tb"));
        assertFalse(Files.exists(dir.resolve("id/score.tsv")));
        assertEquals(2,run("estimate-original","bad","--scores",bed.toString(),"--id","1"));
    }
    @Test void documentsOutputAndExecutesTheSourceNotebookBlocks() throws Exception {
        var b=new ByteArrayOutputStream();
        try(var stream=new PrintStream(b)) {assertEquals(0,MoscoverOriginalCli.run("estimate-original",new String[]{"--help"},stream,stream));}
        assertTrue(b.toString().contains("mLOY_CF_script"));
        try(var in=getClass().getResourceAsStream("/org/jlinalg/cli/moscovery/original.R")) {
            assertNotNull(in);
            String r=new String(in.readAllBytes(),StandardCharsets.UTF_8);
            assertTrue(r.contains("eval(parse(text = block), envir = fit)"));
            assertTrue(r.contains("Repeated sample labels were retained"));
            assertTrue(r.contains("The header-only cohort produced zero estimates"));
            assertTrue(r.contains("system2(file.path(R.home(\"bin\"), \"Rscript\")"));
        }
    }
}
