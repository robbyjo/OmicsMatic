/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LushCliTest {
    @TempDir Path dir;
    private static final String HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tw1\n";
    private static final String CALL = "1A\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\n";
    private String run(int code,String... options) throws IOException {
        var output = new ByteArrayOutputStream();
        var args = new ArrayList<>(Arrays.asList(options));
        Path out = dir.resolve("result");
        args.addAll(List.of("--out",out.toString()));
        try (var stream = new PrintStream(output)) {
            assertEquals(code,LushCli.run(args.toArray(String[]::new),stream,stream),output::toString);
        }
        assertFalse(Files.exists(out.resolve("run")));
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        if (code!=0) {
            String marker = code==3?"SKIP3":"FAIL2";
            assertTrue(output.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            for (String name : List.of("decisions.tsv","retained.vcf","summary.tsv","sample.tsv","genotypes.vcf.gz","calls.g.vcf.gz"))
                assertFalse(Files.exists(out.resolve(name)));
        }
        return output.toString();
    }
    private String file(String data) throws IOException {
        return Files.writeString(dir.resolve("a.vcf"),data).toString();
    }
    @Test void noRuntime() throws IOException {
        run(3,"genotype","--gvcf",file("data"));
    }
    @Test void missingFile() throws IOException {
        run(3,"filter","--vcf",dir.resolve("absent").toString());
    }
    @Test void lateError() throws IOException {
        run(2,"filter","--vcf",file(HEAD+CALL+"bad\n"),"--missing","ignore");
    }
    @Test void badRules() throws IOException {
        run(2,"filter","--vcf",file(HEAD+CALL),"--rules","all");
    }
    @Test void badTime() throws IOException {
        run(2,"genotype","--gvcf",file("data"),"--timeout","-1");
    }
    @Test void unresolved() throws IOException {
        String msg = run(0,"filter","--vcf",file(HEAD+CALL));
        assertTrue(msg.contains("NO_RESULT"));
        assertTrue(Files.readString(dir.resolve("result/decisions.tsv")).contains("UNRESOLVED"));
        assertTrue(Files.readString(dir.resolve("result/analysis-status.json")).contains("NO_RESULT"));
    }
    @Test void optedIn() throws IOException {
        String msg = run(0,"filter","--vcf",file(HEAD+CALL),"--missing","ignore");
        assertTrue(msg.contains("IGNORED_"));
        assertEquals(HEAD+CALL,Files.readString(dir.resolve("result/retained.vcf")));
    }
    @Test void authors() throws IOException {
        String msg = run(0,"filter","--vcf",file(HEAD+CALL),"--rules","authors","--missing","ignore");
        assertTrue(msg.contains("NO_RESULT"));
        assertTrue(Files.readString(dir.resolve("result/decisions.tsv")).contains("MAF_LT_0.05"));
    }
    @Test void isolatedOptions() {
        assertEquals(2,LushCli.run(new String[]{"genotype","--rules","paper"},System.out,System.err));
    }
}
