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

class SvimmerCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private final ByteArrayOutputStream errors = new ByteArrayOutputStream();

    private Path out() { return tmp.resolve("out"); }

    private int call(String... options) {
        var args = new ArrayList<>(List.of("--input",tmp.resolve("inputs.txt").toString(),
                "--chromosomes","20","--out",out().toString()));
        args.addAll(List.of(options));
        return SvimmerCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),
                new PrintStream(errors));
    }

    private void pair() throws Exception {
        Files.writeString(tmp.resolve("inputs.txt"),"one.vcf\ntwo.vcf\n");
        Files.writeString(tmp.resolve("one.vcf"),HEADER+"20\t500\tv1\tA\t<DEL>\t20\tPASS\tSVTYPE=DEL;END=600\n");
        Files.writeString(tmp.resolve("two.vcf"),HEADER+"20\t501\tv2\tC\t<DEL>\t10\tPASS\tSVTYPE=DEL;END=601\n");
    }

    private void diagnostic(String code) throws Exception {
        assertTrue(errors.toString().contains(code));
        assertTrue(Files.readString(out().resolve("WARNINGS.md")).contains(code));
        assertFalse(Files.exists(out().resolve("merged.vcf")));
        assertFalse(Files.exists(out().resolve("summary.tsv")));
    }

    @Test void twoFilesAndTiedMode() throws Exception {
        pair();
        assertEquals(0,call("--ids","true"),errors::toString);
        String text = Files.readString(out().resolve("merged.vcf"));
        assertTrue(text.contains("MERGED_IDS=v1,v2;NUM_MERGED_SVS=2;STDDEV_POS=0.71,0.71"));
        assertTrue(Files.readString(out().resolve("summary.tsv")).contains("sites\t1\ntied_sites\t1"));
        assertTrue(Files.readString(out().resolve("manifest.yaml")).contains("ordered_vcf_sha256"));
        assertTrue(Files.readString(out().resolve("analysis-status.json")).contains("completed"));
        assertEquals(2,call("--max-distance","0"));
        assertEquals(text,Files.readString(out().resolve("merged.vcf")));
    }

    @Test void preserveConfiguredThreshold() throws Exception {
        pair();
        assertEquals(0,call("--max-distance","0","--max-size-difference","-1"));
        assertTrue(Files.readString(out().resolve("summary.tsv")).contains("sites\t2\ntied_sites\t0"));
    }

    @Test void absentContig() throws Exception {
        Files.writeString(tmp.resolve("inputs.txt"),"x.vcf\n");
        Files.writeString(tmp.resolve("x.vcf"),HEADER+"1\t40\ta\tG\t<INS>\t.\t.\tSVTYPE=INS\n");
        assertEquals(0,call());
        assertTrue(Files.readString(out().resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(errors.toString().contains("NO_RESULT"));
    }

    @Test void missingList() throws Exception {
        assertEquals(3,call());
        diagnostic("SKIP3");
    }

    @Test void missingVcf() throws Exception {
        Files.writeString(tmp.resolve("inputs.txt"),"unavailable.vcf\n");
        assertEquals(3,call());
        diagnostic("SKIP3");
    }

    @ParameterizedTest
    @ValueSource(strings={"", "one.vcf\n\n", "one.vcf\n./one.vcf\n", "inputs.txt\n"})
    void malformedList(String list) throws Exception {
        pair();
        Files.writeString(tmp.resolve("inputs.txt"),list);
        assertEquals(2,call());
        diagnostic("FAIL2");
    }

    @Test void noPartialOutputOnError() throws Exception {
        pair();
        Files.writeString(tmp.resolve("two.vcf"),HEADER+"20\t50\tb\tG\t<OTHER>\t.\t.\tSVTYPE=UNKNOWN\n");
        assertEquals(2,call());
        diagnostic("FAIL2");
    }

    @Test void noInvalidOptions() throws Exception {
        pair();
        assertEquals(2,call("--max-distance","-1"));
        diagnostic("FAIL2");
    }
}
