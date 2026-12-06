/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SnpAdWorkflowTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    private int run(String... args) {
        var cli = new ArrayList<>(List.of("snpad"));
        cli.addAll(Arrays.asList(args));
        log.reset();
        try (var stream = new PrintStream(log)) {
            return JLinAlgCli.run(cli.toArray(String[]::new),stream,stream);
        }
    }

    @Test void bedCoordinatesFieldChoiceAndThresholdEquality() throws Exception {
        String vcf = HEADER + "\tS\n"
            + "1\t4\t.\tA\tG\t30\t.\tDP=9\tGT:DP:GQ\t0/1:4:30\n"
            + "1\t5\t.\tA\tG\t30\t.\tDP=3\tGT:DP:GQ\t0/1:4:29\n"
            + "1\t6\t.\tA\t.\t28\t.\tDP=4\tGT:DP:GQ\t0/0:51:30\n"
            + "1\t7\t.\tA\tC\t.\t.\tDP=4\tGT:DP:GQ\t0/1:4:30\n"
            + "1\t8\t.\tA\tC\t60\t.\t.\tGT:GQ\t0/1:30\n"
            + "1\t9\t.\tA\tC\t60\t.\tDP=9\tGT:DP:GQ\t0/1:9:30\n";
        Path gz = temp.resolve("in.vcf.bgz");
        try (var output=new GZIPOutputStream(Files.newOutputStream(gz))) { output.write(vcf.getBytes(StandardCharsets.UTF_8)); }
        Path bed = Files.writeString(temp.resolve("pass.bed"),"1\t4\t8\n");
        Path a = temp.resolve("a");
        String[] args={"filter-calls","--vcf",gz.toString(),"--mappable-bed",bed.toString(),"--depth-field","FORMAT/DP",
            "--quality-field","FORMAT/GQ","--max-depth","50","--out",a.toString()};
        assertEquals(0,run(args),log::toString);
        assertEquals(List.of(vcf.split("\n")[5]),Files.readAllLines(a.resolve("filtered.vcf")).subList(2,3));
        assertEquals("6\t2\t1\t0\t1\t0\t1\t1",Files.readAllLines(a.resolve("filter-counts.tsv")).get(1));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("lack the selected depth"));
        assertEquals(2,run(args));
        Path b = temp.resolve("b");
        assertEquals(0,run("filter-calls","--vcf",gz.toString(),"--mappable-bed",bed.toString(),"--depth-field","INFO/DP",
            "--quality-field","QUAL","--out",b.toString()));
        assertEquals("6\t2\t1\t1\t0\t1\t1\t0",Files.readAllLines(b.resolve("filter-counts.tsv")).get(1));
    }

    @Test void multiSamplePhasingMultiallelicMissingAndPloidy() throws Exception {
        Path file=Files.writeString(temp.resolve("multi.vcf"),HEADER+"\tS1\tS2\n"
            +"ALL\t1\t.\tA\t.\t.\t.\t.\tGT\t0/0\t0\n"
            +"ALL\t2\t.\tC\tG,T\t.\t.\t.\tGT\t1|2\t./.\n"
            +"2\t1\t.\tC\tG\t.\t.\t.\tGT\t1/1\t1/.\n"
            +"2\t2\t.\tT\tA\t.\t.\t.\tGT\t.\t0/1/1\n");
        Path a=temp.resolve("a");
        assertEquals(0,run("heterozygosity","--vcf",file.toString(),"--out",a.toString()),log::toString);
        var lines=Files.readAllLines(a.resolve("heterozygosity.tsv"));
        assertEquals(7,lines.size());
        assertTrue(lines.contains("S1\tALL\t1\t1\t0\t2\t0\t0\t0.5\tchromosome"));
        assertTrue(lines.contains("S1\tALL\t1\t1\t1\t3\t1\t0\t0.3333333333333333\tall"));
        assertTrue(lines.contains("S2\tALL\t0\t0\t0\t0\t2\t2\tNA\tall"));
        Path mask=Files.writeString(temp.resolve("one.bed"),"ALL\t1\t2\n");
        Path b=temp.resolve("b");
        assertEquals(0,run("heterozygosity","--vcf",file.toString(),"--regions-bed",mask.toString(),"--out",b.toString()));
        assertTrue(Files.readString(b.resolve("WARNINGS.md")).contains("invariant callable sites"));
        assertTrue(Files.readAllLines(b.resolve("heterozygosity.tsv")).contains("S1\tALL\t0\t1\t0\t1\t0\t0\t1.0\tall"));
    }

    @Test void malformedGenotypesReferenceBlocksAndUndefinedPosteriorsFailAtomically() throws Exception {
        String[] records={"1\t1\t.\tA\tT\t.\t.\t.\tGT\t0/2","1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=6\tGT\t0/0",
            "1\t1\t.\tA\t.\t9223372036854775808\t.\t.\tGT\t0/0"};
        for (int i=0;i<records.length;i++) {
            Path file=Files.writeString(temp.resolve("bad"+i+".vcf"),HEADER+"\tS\n"+records[i]+"\n");
            Path dest=temp.resolve("bad"+i);
            assertEquals(2,run("heterozygosity","--vcf",file.toString(),"--out",dest.toString()));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(dest.resolve("heterozygosity.tsv")));
        }
    }

    @Test void perSiteEstimatorRejectsDuplicateOutOfOrderAndCalledNonNucleotides() throws Exception {
        String first="1\t1\t.\tA\tC\t30\t.\t.\tGT\t0/1\n";
        String[] rest={first, "1\t1\t.\tA\tG\t30\t.\t.\tGT\t0/1\n",
            "1\t2\t.\tC\t*\t30\t.\t.\tGT\t0/1\n", "1\t2\t.\tC\t<DEL>\t30\t.\t.\tGT\t1/1\n",
            "1\t2\t.\tCA\tC\t30\t.\t.\tGT\t1/1\n", "1\t2\t.\tG\tG\t30\t.\t.\tGT\t0/1\n",
            "1\t2\t.\tC\tA\t30\t.\t.\tGT:GQ\t0/1:9223372036854775808\n"};
        for (int i=0;i<rest.length;i++) {
            Path file=Files.writeString(temp.resolve("site"+i+".vcf"),HEADER+"\tS\n"+first+rest[i]);
            Path dest=temp.resolve("site"+i);
            assertEquals(2,run("heterozygosity","--vcf",file.toString(),"--out",dest.toString()));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(dest.resolve("heterozygosity.tsv")));
        }
        Path outOfOrder=Files.writeString(temp.resolve("unsorted.vcf"),HEADER+"\tS\n"+first.replace("1\t1\t","1\t2\t")+first);
        assertEquals(2,run("heterozygosity","--vcf",outOfOrder.toString(),"--out",temp.resolve("unsorted").toString()));
        assertTrue(log.toString().contains("Out-of-order"));
        Path valid=Files.writeString(temp.resolve("mixed.vcf"),HEADER+"\tS\n1\t1\t.\tN\tC,G,*\t30\t.\t.\tGT\t1/2\n");
        Path mixed=temp.resolve("mixed");
        assertEquals(0,run("heterozygosity","--vcf",valid.toString(),"--out",mixed.toString()));
        assertTrue(Files.readAllLines(mixed.resolve("heterozygosity.tsv")).contains("S\tALL\t0\t1\t0\t1\t0\t0\t1.0\tall"));
    }

    @Test void conflictingOriginalOptionsExposeTheEffectiveMode() throws Exception {
        Path dest=temp.resolve("fit-both");
        assertEquals(2,run("fit-original","--fast","true","--estimate-ref-bias","true","--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Choose --fast or --estimate-ref-bias"));
        Path skip=temp.resolve("call-both");
        assertEquals(3,run("call-original","--gl","true","--pplog","true","--input",temp.resolve("missing").toString(),
            "--out",skip.toString()));
        String message=Files.readString(skip.resolve("WARNINGS.md"));
        assertTrue(message.contains("integer posterior scores"));
        assertTrue(message.contains("SKIP3"));
    }

    @Test void packagedDispatcherIdentifiesRequiredUpstreamInputs() throws Exception {
        Path dest=temp.resolve("skip");
        Path sites=Files.writeString(temp.resolve("empty.snpAD"),"");
        assertEquals(3,run("fit-original","--input",sites.toString(),"--source",temp.resolve("missing").toString(),
            "--runtime-dir",temp.toString(),"--out",dest.toString()),log::toString);
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dest.resolve("priors.txt")));
        assertEquals(0,run("--help"));
        assertTrue(log.toString().contains("--quality-field"));
        assertEquals(2,run("unknown"));
    }
}
