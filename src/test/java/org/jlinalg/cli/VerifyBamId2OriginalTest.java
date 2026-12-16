/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VerifyBamId2OriginalTest {
    @TempDir Path dir;

    private int run(String... args) {
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return VerifyBamId2Cli.run(args,sink,sink);
        }
    }
    private List<String> arguments(String name) throws Exception {
        var prefix=dir.resolve("panel");
        Files.writeString(Path.of(prefix+".bed"),"chr1\t0\t1\tA\tC\n");
        Files.writeString(Path.of(prefix+".UD"),"0.56\t-0.32\n");
        Files.writeString(Path.of(prefix+".mu"),"chr1:1_A/C_example\t0.6\n");
        var fasta=dir.resolve("seq.fa");
        Files.writeString(fasta,">chr1\nA\n");
        Files.writeString(Path.of(fasta+".fai"),"chr1\t1\t6\t1\t2\n");
        var pileup=dir.resolve("sample.Pileup");
        Files.writeString(pileup,"chr1\t1\tA\t3\t.,C\tIIII\n");
        return new ArrayList<>(List.of("estimate-original","--pileup",pileup.toString(),"--reference",fasta.toString(),
                "--svd-prefix",prefix.toString(),"--executable",dir.resolve("absent").toString(),"--out",dir.resolve(name).toString()));
    }
    @Test void dispatchAndRelease() throws Exception {
        assertEquals(0,run("--help"));
        assertEquals(0,run("estimate-original","--help"));
        assertEquals(2,run("unregistered"));
        var args=arguments("bad-release");
        args.addAll(List.of("--runtime-version","1.1.3"));
        assertEquals(2,run(args.toArray(String[]::new)));
        assertTrue(Files.readString(dir.resolve("bad-release/WARNINGS.md")).contains("2.0.1"));
    }
    @Test void actualStockNotationReachesMissingRuntime() throws Exception {
        var args=arguments("missing");
        assertEquals(3,run(args.toArray(String[]::new)));
        String warning=Files.readString(dir.resolve("missing/WARNINGS.md"));
        assertTrue(warning.contains("extra quality"));
        assertTrue(warning.contains("VERIFYBAMID2_EXECUTABLE"));
        assertFalse(Files.exists(dir.resolve("missing/result.selfSM")));
    }
    @Test void indexedReferenceAndInputsRequired() throws Exception {
        var args=arguments("no-index");
        Files.delete(dir.resolve("seq.fa.fai"));
        assertEquals(3,run(args.toArray(String[]::new)));
        assertTrue(Files.readString(dir.resolve("no-index/WARNINGS.md")).contains("samtools faidx"));
    }
    @Test void rejectMalformedPanelAndPileup() throws Exception {
        var first=arguments("panel-error");
        Files.writeString(dir.resolve("panel.UD"),"0.2\n");
        assertEquals(2,run(first.toArray(String[]::new)));
        var second=arguments("pileup-error");
        Files.writeString(dir.resolve("sample.Pileup"),"chr1\t1\tA\t4\tACGT\tIII\n");
        assertEquals(2,run(second.toArray(String[]::new)));
    }
    @Test void successfulProcessMustEmitEachRequestedTable() throws Exception {
        Files.createFile(dir.resolve("result.selfSM"));
        var missing = assertThrows(java.io.IOException.class, () -> VerifyBamId2Original.requireProducts(dir,false));
        assertFalse(missing instanceof java.nio.file.NoSuchFileException);
        assertTrue(missing.getMessage().contains("result.Ancestry"));
        Files.createFile(dir.resolve("result.Ancestry"));
        VerifyBamId2Original.requireProducts(dir,false);
        assertThrows(java.io.IOException.class, () -> VerifyBamId2Original.requireProducts(dir,true));
    }

    @Test void warnOnOriginalNoResult() throws Exception {
        var p=dir.resolve("raw.selfSM");
        var header="#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\tFREELK1\tFREELK0\tFREE_RH\tFREE_RA\tCHIPMIX\tCHIPLK1\tCHIPLK0\tCHIP_RH\tCHIP_RA\tDPREF\tRDPHET\tRDPALT";
        Files.writeString(p,header+"\nx\tNA\tNA\t1\t0\t0\t-nan\t0\t0\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n");
        var warnings=new ArrayList<String>();
        VerifyBamId2Original.inspectSelf(p,1,warnings);
        assertEquals(1,warnings.size());
        assertTrue(warnings.get(0).contains("no interpretable contamination estimate"));
    }
}
