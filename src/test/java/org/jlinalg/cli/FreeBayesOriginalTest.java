/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FreeBayesOriginalTest {
    @TempDir Path tmp;

    @Test void repeatedBamsAndPaperSwitchesRemainDistinct() throws Exception {
        List<String> bams = new ArrayList<>();
        var options = FreeBayesOriginal.parse(new String[]{"--bam","one.bam","--variant-input","known.vcf.gz",
                "--bam","second.bam","--only-use-input-alleles","--report-monomorphic","--min-alternate-fraction","0",
                "--pooled-continuous","false"}, bams);
        assertEquals(List.of("one.bam","second.bam"), bams);
        var settings = FreeBayesOriginal.settings(options);
        assertTrue(settings.containsAll(List.of("--report-monomorphic","--only-use-input-alleles","--min-alternate-fraction","0")));
        assertFalse(settings.contains("--pooled-continuous"));
        var par = FreeBayesOriginal.settings(Map.of("region","NC_000023.11:1-2781479","ploidy","1",
                "standard-filters","true","variant-input","dbsnp.vcf.gz"));
        assertTrue(par.containsAll(List.of("--standard-filters","--region","NC_000023.11:1-2781479","--ploidy","1")));
        assertFalse(par.contains("--only-use-input-alleles"));
    }

    @Test void incompatibleModesAndInvalidFractionsFail() {
        assertThrows(IOException.class, () -> FreeBayesOriginal.settings(Map.of("only-use-input-alleles","true")));
        assertThrows(IOException.class, () -> FreeBayesOriginal.settings(Map.of("pooled-continuous","true","pooled-discrete","true")));
        assertThrows(IOException.class, () -> FreeBayesOriginal.settings(Map.of("min-alternate-fraction","1.1")));
        assertThrows(IOException.class, () -> FreeBayesOriginal.settings(Map.of("targets","b","region","1:0-5")));
    }

    @Test void missingOriginalWritesAnActionableSkip() throws Exception {
        Path target = tmp.resolve("skipped");
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,FreeBayesOriginal.run(new String[]{"--runtime-version","1.3.2","--out",target.toString()},log,log));
        }
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(target.resolve("calls.vcf")));
    }

    private static final String HEADER = "##fileformat=VCFv4.2\n##source=freeBayes v1.3.4\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n";

    @Test void multiallelicHaplotypesAndSupportAreRetained() throws Exception {
        Path vcf=tmp.resolve("calls.vcf");
        String table=HEADER+"q\t12\t.\tAA\tA,ACT\t40\t.\tTYPE=del,complex\tGT:AD:RO:AO\t1/2:1,5,6:1:5,6\n"
                +"q\t14\t.\tC\t.\t0\t.\t.\tGT:DP:RO\t0/0:7:7\n";
        Files.writeString(vcf,table);
        Map<String,Object> m=new HashMap<>();
        FreeBayesOriginal.inspectVcf(vcf,"v1.3.4",m);
        assertEquals(2L,m.get("vcf_records"));
        assertEquals(1L,m.get("records_with_alt"));
        assertEquals(1L,m.get("records_with_ad_ro_ao_format"));
        assertEquals(Map.of("del",1L,"complex",1L),m.get("alternate_allele_types"));
        assertEquals(table, Files.readString(vcf));
    }

    @Test void noCallsAndDamagedOutputHaveDistinctDiagnostics() throws Exception {
        Path vcf=tmp.resolve("calls.vcf");
        Files.writeString(vcf,HEADER);
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->FreeBayesOriginal.inspectVcf(vcf,"v1.3.4",new HashMap<>()));
        Files.writeString(vcf,HEADER+"q\t1\t.\tA\tT\n");
        assertThrows(IOException.class,()->FreeBayesOriginal.inspectVcf(vcf,"v1.3.4",new HashMap<>()));
        Files.writeString(vcf,HEADER);
        assertThrows(IOException.class,()->FreeBayesOriginal.inspectVcf(vcf,"v1.3.2",new HashMap<>()));
    }
}
