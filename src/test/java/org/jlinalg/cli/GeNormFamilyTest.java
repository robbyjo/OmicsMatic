/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GeNormFamilyTest {
    @TempDir Path dir;
    final ByteArrayOutputStream text=new ByteArrayOutputStream();
    int command(String... args) {
        try (PrintStream out=new PrintStream(text)) {return GeNormFamily.run(args,out,out);}
    }
    Path input() throws Exception {
        Path f=dir.resolve("expression.tsv");
        Files.writeString(f,"sample_id\tA\tB\tC\ns1\t1\t2\t3\ns2\t2\t3\t4\n");
        return f;
    }
    @Test void familyHelpShowsAllFourOperationsOnce() {
        assertEquals(0,command("--help"));
        String help=text.toString(StandardCharsets.UTF_8);
        for (String op:new String[]{"rank","normalize","rank-normqpcr","deltacq-normqpcr"})
            assertEquals(1,help.lines().filter(x->x.startsWith("genorm "+op+" --input ")).count());
    }
    @Test void missingInputSkips() throws Exception {
        Path out=dir.resolve("run");
        assertEquals(3,command("rank-normqpcr","--input",dir.resolve("absent").toString(),"--scale","quantity","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));
    }
    @Test void missingRscriptSkipsWithInstructions() throws Exception {
        Path out=dir.resolve("run");
        assertEquals(3,command("rank-normqpcr","--input",input().toString(),"--scale","log2-quantity",
                "--rscript",dir.resolve("absent.exe").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1.58.0"));
        assertFalse(Files.exists(out.resolve("ranking.tsv")));
    }
    @Test void unsupportedScaleFailsBeforeLaunch() throws Exception {
        Path out=dir.resolve("run");
        assertEquals(2,command("rank-normqpcr","--input",input().toString(),"--scale","cq","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("scale"));
    }
    @Test void rawCqRequiresExplicitReferenceMean() throws Exception {
        Path out=dir.resolve("run");
        assertEquals(2,command("deltacq-normqpcr","--input",input().toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("reference-mean"));
    }
}
