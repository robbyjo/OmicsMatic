/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

class GvcfSexCheckCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream text=new ByteArrayOutputStream();
    private final PrintStream log=new PrintStream(text);
    private Path analysis;
    private Path panel,vcf;

    private void inputs() throws IOException {
        panel=Files.writeString(dir.resolve("two sites.tsv"),"CHROM\tPOS\tREF\tALT\tAF_NFE\nX\t1\tA\tG\t0.5\nX\t2\tC\tT\t0.4\n");
        vcf=Files.writeString(dir.resolve("calls.vcf"),"##fileformat=VCFv4.2\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                +"chrX\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
        analysis=dir.resolve("qc");
    }

    private void check(int code,String marker,String... extra) throws IOException {
        var args=new ArrayList<>(List.of("gvcf-sexcheck","--input",vcf.toString(),"--panel",panel.toString(),
                "--out",analysis.toString(),"--no-log","--no-config"));
        Collections.addAll(args,extra);
        assertEquals(code,JLinAlgCli.run(args.toArray(String[]::new),log,log),text::toString);
        assertTrue(text.toString().contains(marker),text::toString);
        assertTrue(Files.readString(analysis.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(analysis.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertEquals(code==0,Files.isRegularFile(analysis.resolve("summary.tsv")));
    }

    @Test void completeCallsRequiredByDefault() throws IOException {
        inputs();
        check(0,"NO_RESULT");
        assertTrue(Files.readString(analysis.resolve("summary.tsv")).contains("\tNO_RESULT\t"));
        assertTrue(Files.readString(analysis.resolve("analysis-status.json")).contains("no_result"));
    }
    @Test void explicitCoverageAndHashes() throws IOException {
        inputs();
        check(0,"Only 1 of 2","--min-call-rate","0.50");
        Path s=analysis.resolve("summary.tsv");
        assertTrue(Files.readString(s).contains("\tFEMALE\tOK"));
        String manifest=Files.readString(analysis.resolve("manifest.yaml"));
        assertTrue(manifest.contains(FollowupSupport.hash(panel)));
        assertTrue(manifest.contains(FollowupSupport.hash(vcf)));
        var original=FollowupSupport.hash(s);
        assertEquals(2,GvcfSexCheckCli.run(new String[]{"--out",analysis.toString()},log,log));
        assertEquals(original,FollowupSupport.hash(s));
    }
    @Test void missingPanel() throws IOException {
        inputs();panel=dir.resolve("no-panel");check(3,"SKIP3");
    }
    @Test void missingVcf() throws IOException {
        inputs();vcf=dir.resolve("no-calls");check(3,"SKIP3");
    }
    @Test void zeroSiteMinimum() throws IOException {
        inputs();check(2,"FAIL2","--min-sites","0");
    }
    @Test void invalidRate() throws IOException {
        inputs();check(2,"FAIL2","--min-call-rate","1.00000000000000001");
    }
    @Test void helpAndUnknownOption() {
        assertEquals(0,GvcfSexCheckCli.run(new String[]{"--help"},log,log));
        for (String token : List.of("AF_NFE","GenotypeGVCFs","NO_RESULT","SKIP3","FAIL2","UNDETERMINED"))
            assertTrue(text.toString().contains(token));
        assertEquals(2,GvcfSexCheckCli.run(new String[]{"--unknown","Y"},log,log));
    }
}
