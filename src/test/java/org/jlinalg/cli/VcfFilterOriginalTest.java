/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VcfFilterOriginalTest {
    @TempDir Path dir;
    final ByteArrayOutputStream stream = new ByteArrayOutputStream();
    int run(String... args) {
        try (var out = new PrintStream(stream)) { return VcfFilterOriginal.run(args, out, out); }
    }
    Path vcf() throws Exception {
        return Files.writeString(dir.resolve("input.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    }
    @Test void helpExplainsAlleleRemovalAndOptionalPreprocessing() {
        assertEquals(0, run("filter-original","--help"));
        assertTrue(stream.toString().contains("vcfsnps then vcfbiallelic"));
        assertTrue(stream.toString().contains("ALT alleles"));
    }
    @Test void missingVcfAndMissingExecutableAreSkipped() throws Exception {
        for (String name : List.of("absent","runtime")) {
            Path in = name.equals("absent") ? dir.resolve("no.vcf") : vcf();
            Path out = dir.resolve(name);
            assertEquals(3, run("filter-original","--input",in.toString(),"--expression","QUAL > 20",
                    "--exe",dir.resolve("no-executable").toString(),"--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
            assertFalse(Files.exists(out.resolve("filtered.vcf")));
        }
    }
    @Test void conflictingFilterSourcesFail() throws Exception {
        assertEquals(2, run("filter-original","--input",vcf().toString(),"--expression","QUAL > 1",
                "--filters","unused.txt","--out",dir.resolve("out").toString()));
    }
    @Test void emptyExpressionsAndInvalidSiteFail() throws Exception {
        Path in = vcf();
        Path empty = Files.writeString(dir.resolve("empty.txt"), " \n\n");
        assertEquals(2, run("filter-original","--input",in.toString(),"--filters",empty.toString(),"--out",dir.resolve("empty").toString()));
        assertEquals(2, run("filter-original","--input",in.toString(),"--expression","QUAL > 1","--site","invalid","--out",dir.resolve("site").toString()));
    }
    @Test void executableDigestIsCheckedBeforeStartingUnqualifiedExecutable() throws Exception {
        String name = System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java";
        Path java = Path.of(System.getProperty("java.home"), "bin", name), out = dir.resolve("out");
        assertEquals(2, run("filter-original","--input",vcf().toString(),"--expression","QUAL > 2",
                "--exe",java.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SHA-256 differs"));
        assertFalse(Files.exists(out.resolve("filtered.vcf")));
    }
}
