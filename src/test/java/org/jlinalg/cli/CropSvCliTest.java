/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CropSvCliTest {
    @TempDir Path tmp;

    private int run(String... args) {
        var out = new PrintStream(new ByteArrayOutputStream());
        return CropSvCli.run(args,out,out);
    }
    private String text(String name) throws IOException {
        return Files.readString(tmp.resolve("out").resolve(name));
    }
    private Path vcf(String row) throws IOException {
        return Files.writeString(tmp.resolve("raw.vcf"),"##fileformat=VCFv4.2\n##source=cuteSV-2.1.1\n"
                +"##contig=<ID=chr1,length=30000>\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNULL\n"+row);
    }
    @Test void pinEmptyPackageMarkerWithoutRelaxingInputChecks() throws IOException {
        Path file = Files.createFile(tmp.resolve("__init__.py"));
        var pin = CropSvCli.packageMarker(file);
        assertEquals("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",pin.sha256());
        assertThrows(IOException.class, () -> AnalysisFileSupport.Pin.read(file));
        Files.writeString(file,"changed");
        assertThrows(IOException.class,pin::check);
    }
    @Test void exactCalls() throws IOException {
        var cute = CropSvCli.caller("cutesv");
        var svim = CropSvCli.caller("svim");
        assertEquals("2.1.1",cute.version());
        assertEquals("2.0.0",svim.version());
        assertEquals(List.of("exe","reads.bam","reference.fa","raw.vcf","scratch",
                "--max_cluster_bias_INS","1000","--diff_ratio_merging_INS","0.9",
                "--max_cluster_bias_DEL","1000","--diff_ratio_merging_DEL","0.5","--threads","1"),
                CropSvCli.command(cute,Path.of("exe"),"NULL",Map.of()));
        assertEquals(List.of("exe","alignment","--sample","A","scratch","reads.bam","reference.fa"),
                CropSvCli.command(svim,Path.of("exe"),"A",Map.of()));
        assertThrows(IOException.class,() -> CropSvCli.command(svim,Path.of("exe"),"A",Map.of("threads","2")));
        assertThrows(IOException.class,() -> CropSvCli.caller("svim-asm"));
    }
    @Test void missingSoftware() throws IOException {
        assertEquals(3,run("call","--caller","cutesv","--out",tmp.resolve("out").toString()));
        assertTrue(text("WARNINGS.md").contains("SKIP3"));
        assertTrue(text("analysis-status.json").contains("skipped"));
        assertFalse(Files.exists(tmp.resolve("out/run")));
        assertFalse(Files.exists(tmp.resolve("out/raw.vcf")));
    }
    @Test void validateRequiredSample() throws IOException {
        assertEquals(2,run("call","--caller","svim","--out",tmp.resolve("out").toString()));
        assertTrue(text("WARNINGS.md").contains("--sample"));
        assertEquals(2,run("filter","--caller","svim","--threads","8"));
    }
    @Test void nativeFilterWithoutRuntime() throws IOException {
        String row = "chr1\t100\tv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=220;SVLEN=-120;RE=4\tGT\t./.\n";
        Path file = vcf(row);
        String original = Files.readString(file);
        String[] args = {"filter","--caller","cutesv","--vcf",file.toString(),"--out",tmp.resolve("out").toString()};
        assertEquals(0,run(args));
        assertEquals(original,text("filtered.vcf"));
        assertTrue(text("summary.tsv").contains("input_check_passed"));
        assertTrue(text("decisions.tsv").contains("\tKEEP\t"));
        assertEquals(2,run(args));
        assertEquals(original,text("filtered.vcf"));
        assertEquals(original,Files.readString(file));
        assertFalse(Files.exists(tmp.resolve("out/raw.vcf")));
    }
    @Test void noEvidenceIsNotZero() throws IOException {
        var p = vcf("chr1\t100\tv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=220;SVLEN=-120\tGT\t./.\n");
        assertEquals(0,run("filter","--caller","cutesv","--vcf",p.toString(),"--out",tmp.resolve("out").toString()));
        assertTrue(text("analysis-status.json").contains("NO_RESULT"));
        assertTrue(text("WARNINGS.md").contains("lacking required evidence"));
        assertTrue(text("decisions.tsv").contains("MISSING_RE"));
    }
    @Test void retainSubtypeAndWarnOnMergerLimit() throws IOException {
        var p = vcf("chr1\t100\tv1\tN\t<DUP:INT>\t16\tPASS\tSVTYPE=DUP:INT;END=220;SVLEN=120\tGT:DP\t0/1:10\n");
        Files.writeString(p,Files.readString(p).replace("cuteSV-2.1.1","SVIM-v2.0.0"));
        assertEquals(0,run("filter","--caller","svim","--sample","NULL","--vcf",p.toString(),
                "--out",tmp.resolve("out").toString()));
        assertTrue(text("summary.tsv").contains("incompatible"));
        assertTrue(text("WARNINGS.md").contains("Skip SURVIVOR"));
        assertTrue(text("filtered.vcf").contains("SVTYPE=DUP:INT"));
    }
    @Test void malformedNoPartialOutput() throws IOException {
        Path p = vcf("bad\n");
        assertEquals(2,run("filter","--caller","cutesv","--vcf",p.toString(),"--out",tmp.resolve("out").toString()));
        assertTrue(text("WARNINGS.md").contains("FAIL2"));
        for (String f : List.of("run","filtered.vcf","decisions.tsv","summary.tsv"))
            assertFalse(Files.exists(tmp.resolve("out").resolve(f)));
    }
}
