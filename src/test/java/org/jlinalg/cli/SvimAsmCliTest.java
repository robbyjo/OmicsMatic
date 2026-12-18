/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SvimAsmCliTest {
    @TempDir Path tmp;
    private int run(String... args) {
        var list = new ArrayList<>(List.of(args));
        list.add("--out");
        list.add(tmp.resolve("out").toString());
        var log = new PrintStream(OutputStream.nullOutputStream());
        return SvimAsmCli.run(list.toArray(String[]::new),log,log);
    }
    private String read(String file) throws IOException { return Files.readString(tmp.resolve("out").resolve(file)); }

    @Test void studyFlags() {
        assertEquals(List.of("exe","haploid","--query_names","--interspersed_duplications_as_insertions",
                "--min_sv_size","50","--sample","ID","calls","first.bam","reference.fa"),
                SvimAsmCli.command("exe","haploid","ID"));
        assertEquals(List.of("exe","diploid","--query_names","--interspersed_duplications_as_insertions",
                "--min_sv_size","50","--sample","ID","calls","first.bam","second.bam","reference.fa"),
                SvimAsmCli.command("exe","diploid","ID"));
    }
    @ParameterizedTest @ValueSource(strings={"1.0.2","1.0.3"})
    void missingRuntime(String version) throws IOException {
        assertEquals(3,run("call","--release",version,"--mode","haploid","--sample","s","--bam","unused"));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
        assertTrue(read("WARNINGS.md").contains("prepare.py"));
        assertTrue(read("analysis-status.json").contains("skipped"));
        assertFalse(Files.exists(tmp.resolve("out/run")));
    }
    @Test void wrongRelease() throws IOException {
        Files.writeString(tmp.resolve("runtime.tsv"),"svim-asm\t1.0.2\t"+SvimAsmRuntime.V102+"\n");
        assertEquals(2,run("call","--release","1.0.3","--mode","haploid","--sample","s",
                "--runtime",tmp.toString()));
        assertTrue(read("WARNINGS.md").contains("Expected svim-asm 1.0.3"));
    }
    @Test void requirePloidy() {
        assertThrows(IOException.class,()-> SvimAsmCli.checkCall(Map.of("mode","haploid","bam2","q","sample","A")));
        assertThrows(IOException.class,()-> SvimAsmCli.checkCall(Map.of("mode","haploid","bam2-index","q","sample","A")));
        assertThrows(IOException.class,()-> SvimAsmCli.checkCall(Map.of("mode","diploid","sample","A")));
        assertThrows(IOException.class,()-> SvimAsmCli.checkCall(Map.of("mode","haploid","sample","bad name")));
        assertDoesNotThrow(()-> SvimAsmCli.checkCall(Map.of("mode","diploid","bam2","q","sample","A")));
    }
    @ParameterizedTest @ValueSource(strings={"[ERROR  ]  bad\n[INFO   ]  Done.\n","Traceback (most recent call last):",
        "[INFO   ]  Drawing","[CRITICAL]  failed\n[INFO   ]  Done.",""})
    void rejectZeroExitFailure(String text) throws IOException {
        Path log = Files.writeString(tmp.resolve("sample.log"),text);
        assertThrows(IOException.class,()->SvimAsmCli.checkLog(log));
    }
    @Test void normalCompletion() throws IOException {
        SvimAsmCli.checkLog(Files.writeString(tmp.resolve("sample.log"),"2026-01-01 [INFO   ]  Done.\n"));
    }
    @Test void noMatchUndefinedF1() throws IOException {
        Path summary = Files.writeString(tmp.resolve("summary.json"),
                "{\"TP-base\":0,\"TP-comp\":0,\"FN\":1,\"FP\":1,\"precision\":0.0,\"recall\":0.0,\"f1\":null}");
        assertEquals(0,run("metrics","--summary",summary.toString()));
        assertTrue(read("analysis-status.json").contains("NO_RESULT"));
        assertTrue(read("metrics.tsv").contains("\tNA"));
        assertTrue(read("WARNINGS.md").contains("undefined"));
        String text = read("manifest.yaml");
        assertEquals(2,run("metrics","--summary",summary.toString()));
        assertEquals(text,read("manifest.yaml"));
    }
    @Test void failedMetricLeavesNoResultFiles() throws IOException {
        assertEquals(2,run("metrics","--summary",Files.writeString(tmp.resolve("bad"),"{}").toString()));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
        for (String s : List.of("metrics.tsv","run","benchmark"))
            assertFalse(Files.exists(tmp.resolve("out/"+s)));
    }
    @Test void nativeFilter() throws IOException {
        Path vcf = Files.writeString(tmp.resolve("graph.vcf"),
                "##fileformat=VCFv4.2\n##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n"+
                "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">\n"+
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\ta\tA\tG\t.\tPASS\tLV=1;PS=p\n");
        assertEquals(0,run("filter","--stage","both","--vcf",vcf.toString()));
        assertTrue(read("analysis-status.json").contains("NO_RESULT"));
        assertFalse(read("filtered.vcf").contains("chr1\t1\t"));
    }
}
