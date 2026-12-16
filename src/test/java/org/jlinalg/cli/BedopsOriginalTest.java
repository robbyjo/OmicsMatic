/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BedopsOriginalTest {
    @TempDir Path dir;

    int run(String... options) {
        var args=new ArrayList<>(List.of(options));
        args.addAll(List.of("--bin-dir",dir.resolve("missing-bin").toString(),"--out",dir.resolve("result").toString()));
        try(var out=new PrintStream(new ByteArrayOutputStream())) {return BedopsOriginal.run(args.toArray(String[]::new),out,out);}
    }
    @Test void allFourHelpRoutesWork() {
        for(String cmd:List.of("wig2bed-original","bedmap-original","everything-original","closest-features-original")) {
            var b=new ByteArrayOutputStream();
            try(var out=new PrintStream(b)) {assertEquals(0,BedopsOriginal.run(new String[]{cmd,"--help"},out,out));}
            assertTrue(b.toString().contains("--runtime-version"));
        }
    }
    @Test void absentWigSkips() throws Exception {
        assertEquals(3,run("wig2bed-original","--input",dir.resolve("absent.wig").toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Restore readable"));
        assertFalse(Files.exists(dir.resolve("result/converted.bed")));
    }
    @Test void missingUpstreamExplainsInstallation() throws Exception {
        Path file=Files.createFile(dir.resolve("empty.bed"));
        assertEquals(3,run("closest-features-original","--reference",file.toString(),"--map",file.toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("--bin-dir"));
        assertFalse(Files.exists(dir.resolve("result/closest.tsv")));
    }
    @Test void overlappingRulesAreExclusive() throws Exception {
        Path file=Files.createFile(dir.resolve("empty.bed"));
        assertEquals(2,run("bedmap-original","--reference",file.toString(),"--map",file.toString(),
                "--operations","echo,sum","--range","150","--bp-ovr","1"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Choose one overlap rule"));
    }
    @Test void rosterUsesItsOwnDirectory() throws Exception {
        Path file=Files.writeString(dir.resolve("list.txt"),"unreleased.bed\n");
        assertEquals(3,run("everything-original","--inputs",file.toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains(dir.resolve("unreleased.bed").toString()));
    }
    @Test void emptyRosterFailsClearly() throws Exception {
        Path file=Files.createFile(dir.resolve("list.txt"));
        assertEquals(2,run("everything-original","--inputs",file.toString()));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("must contain at least one"));
    }
}
