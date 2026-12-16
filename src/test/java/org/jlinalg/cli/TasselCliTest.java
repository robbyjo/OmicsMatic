/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TasselCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private int run(String... args) { return TasselCli.run(args, new PrintStream(log), new PrintStream(log)); }
    private Path file(String name, String contents) throws IOException { return Files.writeString(dir.resolve(name), contents); }

    @Test void bothRoutesDiscoverableAndOptionsTyped() {
        assertEquals(0, run("--help"));
        assertTrue(log.toString().contains("maf-snps") && log.toString().contains("maf-to-gvcf-original"));
        assertEquals(2, run("typo"));
        assertTrue(TasselCli.Settings.parse(Map.of("sample","Kronos")).index());
        assertThrows(IllegalArgumentException.class, () -> TasselCli.Settings.parse(Map.of("sample","x y")));
        assertThrows(IllegalArgumentException.class, () -> TasselCli.Settings.parse(Map.of("sample","x","output-type","bcf")));
    }

    @Test void modernReverseRequiresAcknowledgementAndForwardIsAdmitted() throws Exception {
        var warnings = new ArrayList<String>();
        var modern = TasselCli.Settings.parse(Map.of("sample","x","anchorwave-version","1.2.6"));
        TasselCli.checkStrand(modern, 0, warnings);
        assertTrue(warnings.isEmpty());
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> TasselCli.checkStrand(modern, 2, warnings));
        var acknowledged = TasselCli.Settings.parse(Map.of("sample","x","anchorwave-version","1.2.6","allow-legacy-reverse","true"));
        TasselCli.checkStrand(acknowledged, 2, warnings);
        assertTrue(warnings.get(0).contains("2 reverse"));
        warnings.clear();
        TasselCli.checkStrand(TasselCli.Settings.parse(Map.of("sample","x","anchorwave-version","1.2.2")), 1, warnings);
        assertTrue(warnings.isEmpty());
        TasselCli.checkStrand(TasselCli.Settings.parse(Map.of("sample","x")), 1, warnings);
        assertFalse(warnings.isEmpty());
    }

    @Test void validatesNameCoordinatesGapsAndStrandAgainstReference() throws Exception {
        Path ref = file("seq.fa", ">chr1A\nACGT\nTGCA\n");
        String block = "a score=9\ns wheat.chr1A 2 4 + 8 GT-TG\ns qry 0 5 - 9 CTATG\n";
        try (var fasta = new TasselReference(ref)) {
            var c = fasta.verify(file("match.maf",block));
            assertEquals(1,c.blocks()); assertEquals(1,c.reverseQueryBlocks());
            assertThrows(IOException.class, () -> fasta.verify(file("bad.maf",block.replace("GT-TG","GA-TG"))));
            assertThrows(IOException.class, () -> fasta.verify(file("reverse.maf",block.replace("4 + 8","4 - 8"))));
            assertThrows(IOException.class, () -> fasta.verify(file("size.maf",block.replace("4 + 8","4 + 9"))));
            assertThrows(IOException.class, () -> fasta.verify(file("a.maf",block.replace("a score=9","a"))));
        }
    }

    @Test void ambiguousNormalizedFastaNamesFail() throws Exception {
        Path ref = file("ambiguous.fa",">Chromosome1\nACGT\n>chr1\nTCGA\n");
        assertThrows(IOException.class, () -> new TasselReference(ref));
    }

    @Test void requiresARealMatchingSampleAndAnIndexWhenRequested() throws Exception {
        String data = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKronos\n1\t2\t.\tC\tT\t.\t.\t.\tGT\t1\n";
        Path v = file("calls.gvcf",data);
        assertEquals(1,TasselCli.validateCalls(v,"Kronos",false));
        assertThrows(IOException.class, () -> TasselCli.validateCalls(v,"Other",false));
        assertThrows(IOException.class, () -> TasselCli.validateCalls(v,"Kronos",true));
    }

    @Test void missingRuntimeProducesRecoverableSkip() throws Exception {
        Path out = dir.resolve("results");
        assertEquals(3,run("maf-to-gvcf-original","--maf",file("x.maf","a score=1\n").toString(),"--reference",
                file("x.fa",">1\nA\n").toString(),"--sample","X","--runtime-dir",dir.resolve("missing").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("V5.2.93"));
    }
}
