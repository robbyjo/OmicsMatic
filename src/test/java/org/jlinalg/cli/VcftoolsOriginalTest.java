/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VcftoolsOriginalTest {
    @TempDir Path dir;

    private int run(String... args) {
        var text = new PrintStream(new ByteArrayOutputStream());
        return VcftoolsOriginal.run(args,text,text);
    }

    private Path javaExecutable() {
        return Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java");
    }

    @Test void missingInputAndRuntimeProduceActionableSkips() throws Exception {
        Path absent = dir.resolve("absent.vcf");
        Path first = dir.resolve("missing-input");
        assertEquals(3,run("pi-original","--input",absent.toString(),"--out",first.toString(),"--runtime-version","0.1.16"));
        assertTrue(Files.readString(first.resolve("WARNINGS.md")).contains("--input"));
        Path input = Files.writeString(dir.resolve("one.vcf"),"##fileformat=VCFv4.2\n");
        Path second = dir.resolve("missing-binary");
        assertEquals(3,run("pi-original","--input",input.toString(),"--out",second.toString(),"--runtime-version","0.1.16"));
        assertTrue(Files.readString(second.resolve("WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(second.resolve("result.sites.pi")));
    }

    @Test void requiresTheRequestedReleaseAndAdmitsNoScientificOutputFromAnotherProgram() throws Exception {
        Path input = Files.writeString(dir.resolve("one.vcf"),"##fileformat=VCFv4.2\n");
        Path out = dir.resolve("wrong-release");
        assertEquals(3,run("pi-original","--input",input.toString(),"--out",out.toString(),"--runtime-version","0.1.16",
                           "--executable",javaExecutable().toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Select VCFtools 0.1.16"));
        assertFalse(Files.exists(out.resolve("result.sites.pi")));
    }

    @Test void invalidOptionsCannotLaunchAStatisticalRun() throws Exception {
        Path input = Files.writeString(dir.resolve("one.vcf"),"##fileformat=VCFv4.2\n");
        Path window = dir.resolve("window");
        assertEquals(2,run("pi-original","--input",input.toString(),"--executable",javaExecutable().toString(),
                           "--out",window.toString(),"--runtime-version","0.1.16","--step","2"));
        assertTrue(Files.readString(window.resolve("WARNINGS.md")).contains("--window"));
        Path maf = dir.resolve("maf");
        assertEquals(2,run("filter-original","--input",input.toString(),"--executable",javaExecutable().toString(),
                           "--out",maf.toString(),"--runtime-version","0.1.15","--maf","NaN"));
        assertTrue(Files.readString(maf.resolve("WARNINGS.md")).contains("--maf"));
        assertFalse(Files.exists(maf.resolve("result.recode.vcf")));
    }
}
