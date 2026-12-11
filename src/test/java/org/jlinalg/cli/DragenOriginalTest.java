/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DragenOriginalTest {
    @TempDir Path temp;

    private Map<String,String> reference() throws IOException {
        Path ref = Files.createDirectories(temp.resolve("reference build"));
        Files.writeString(ref.resolve("hash_table.cfg"), "fixture configuration");
        Files.writeString(ref.resolve("reference.bin"), "fixture reference");
        return new HashMap<>(Map.of("assembly", "GRCh38", "reference", ref.toString()));
    }

    private Path fastq(String name) throws IOException {
        return Files.writeString(temp.resolve(name), "@read\nACGT\n+\nIIII\n");
    }

    private Path vcf(String name, List<String> samples, boolean referenceConfidence, boolean pedigree, boolean row)
            throws IOException {
        var s = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n")
                .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        if (referenceConfidence)
            s.append("##ALT=<ID=NON_REF,Description=\"Any possible alternative allele\">\n");
        if (pedigree)
            s.append("##FORMAT=<ID=DN,Number=1,Type=String,Description=\"De novo classification\">\n")
                    .append("##FORMAT=<ID=DQ,Number=1,Type=Float,Description=\"De novo quality\">\n");
        s.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
                .append(String.join("\t", samples)).append('\n');
        if (row) {
            s.append("chr1\t1\t.\tA\t").append(referenceConfidence ? "<NON_REF>" : "G")
                    .append("\t.\tPASS\t.\tGT");
            for (String sample : samples) s.append("\t0/0");
            s.append('\n');
        }
        return Files.writeString(temp.resolve(name), s);
    }

    private Path pedigree() throws IOException {
        return Files.writeString(temp.resolve("family.ped"),
                "F\tDad\t0\t0\t1\t1\nF\tMom\t0\t0\t2\t1\nF\tKid\tDad\tMom\t2\t2\n");
    }

    @Test void versionPinsReleaseIncludingVendorHostBanner() {
        assertTrue(DragenOriginal.hasVersion("DRAGEN Host Software Version 07.021.602.3.7.5\n", "3.7.5"));
        assertTrue(DragenOriginal.hasVersion("3.7.5", "3.7.5"));
        assertFalse(DragenOriginal.hasVersion("DRAGEN 3.7.50", "3.7.5"));
        assertFalse(DragenOriginal.hasVersion("DRAGEN 3.7.5.1", "3.7.5"));
        assertFalse(DragenOriginal.hasVersion("DRAGMAP 3.7.5", "3.7.5"));
    }

    @Test void pairedReadsAndOutputsUseOriginalArguments() throws Exception {
        var opts = reference();
        Path r1 = fastq("lane one_R1.fastq"), r2 = fastq("lane one_R2.fastq");
        opts.putAll(Map.of("sample","Kid","read-group","grp","read1",r1.toString(),"read2",r2.toString()));
        var record = new HashMap<String,Object>();
        var gvcf = DragenOriginal.prepare(false, opts, temp, record);
        assertEquals(Set.of("Kid"), gvcf.samples());
        assertTrue(gvcf.arguments().containsAll(List.of("--vc-emit-ref-confidence","GVCF","--enable-map-align-output","bam","--RGSM","Kid")));
        assertTrue(gvcf.arguments().contains(r1.toString()));
        assertEquals(64, ((String)record.get("read1_sha256")).length());
        opts.put("emit", "vcf");
        assertFalse(DragenOriginal.prepare(false,opts,temp,record).arguments().contains("--vc-emit-ref-confidence"));
        opts.put("emit", "both");
        assertTrue(DragenOriginal.prepare(false,opts,temp,record).arguments().contains("--vc-enable-vcf-output"));
        opts.put("read2", r1.toString());
        assertThrows(IOException.class, () -> DragenOriginal.prepare(false,opts,temp,record));
    }

    @Test void fastqListSelectsSampleAndRetainsLanePathsWithSpaces() throws Exception {
        var opts = reference();
        var list = new StringBuilder("RGID,RGSM,RGLB,Lane,Read1File,Read2File\n");
        for (int n : List.of(1,2)) list.append("grp").append(n).append(",Kid,Lib,").append(n)
                .append(',').append(fastq("lane " + n + "_1.fq")).append(',').append(fastq("lane " + n + "_2.fq")).append('\n');
        list.append("rg3,Other,Lib,1,irrelevant1.fastq,irrelevant2.fastq\n");
        Path csv = Files.writeString(temp.resolve("fastq list.csv"), list);
        opts.putAll(Map.of("sample","Kid","fastq-list",csv.toString()));
        var record = new HashMap<String,Object>();
        var argv = DragenOriginal.prepare(false,opts,temp,record).arguments();
        assertEquals(2, record.get("selected_read_groups"));
        assertEquals("Kid", argv.get(argv.indexOf("--fastq-list-sample-id")+1));
        assertEquals(csv.toString(), argv.get(argv.indexOf("--fastq-list")+1));
        opts.put("sample","Other");
        assertThrows(IOException.class, () -> DragenOriginal.prepare(false,opts,temp,record));
    }

    @Test void pedigreeAndThreeSingleSampleGvcfsAreCheckedTogether() throws Exception {
        var opts = reference();
        var roles = Map.of("father","Dad", "mother","Mom", "child","Kid");
        for (var role : roles.entrySet())
            opts.put(role.getKey(), vcf(role.getValue()+".vcf",List.of(role.getValue()),true,false,true).toString());
        opts.put("pedigree",pedigree().toString());
        var record = new HashMap<String,Object>();
        var request = DragenOriginal.prepare(true,opts,temp,record);
        assertEquals(Set.of("Dad","Mom","Kid"),request.samples());
        assertEquals(roles,record.get("sample_roles"));
        var argv = request.arguments();
        assertEquals(List.of("--variant",opts.get("mother"),"--variant",opts.get("father"),"--variant",opts.get("child")),
                argv.subList(argv.indexOf("--variant"), argv.indexOf("--pedigree-file")));
        opts.put("mother",opts.get("father"));
        assertThrows(IOException.class, () -> DragenOriginal.prepare(true,opts,temp,record));
        opts.put("mother",vcf("mother-ordinary.vcf",List.of("Mom"),false,false,true).toString());
        assertThrows(IOException.class, () -> DragenOriginal.prepare(true,opts,temp,record));
        assertThrows(IOException.class, () -> DragenOriginal.checkPedigree(pedigree(),
                Map.of("father","Mom", "mother","Dad", "child","Kid")));
    }

    @Test void verifiedGvcfRequiresReferenceConfidenceAndAnAlignmentForTheSample() throws Exception {
        var req = new DragenOriginal.Request(List.of(),Set.of("Kid"),false,"gvcf","kid");
        var record = new HashMap<String,Object>();
        vcf("kid.gvcf",List.of("Kid"),true,false,true);
        assertThrows(IOException.class, () -> DragenOriginal.verifyProducts(temp,req,record,new ArrayList<>()));
        Path bam = temp.resolve("kid.bam");
        var header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1",100));
        var rg = new SAMReadGroupRecord("grp");
        rg.setSample("Kid");
        header.addReadGroup(rg);
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, false, bam.toFile())) {
            var read = new SAMRecord(header);
            read.setReadName("r"); read.setReadString("ACGT"); read.setBaseQualityString("IIII");
            read.setReferenceName("chr1"); read.setAlignmentStart(1); read.setCigarString("4M"); read.setAttribute("RG","grp");
            writer.addAlignment(read);
        }
        var warnings = new ArrayList<String>();
        DragenOriginal.verifyProducts(temp,req,record,warnings);
        assertTrue(warnings.isEmpty());
        assertTrue(((Map<?,?>)record.get("verified_outputs")).containsKey("alignment_bam"));
        vcf("kid.gvcf",List.of("Kid"),true,false,false);
        assertThrows(IOException.class, () -> DragenOriginal.verifyProducts(temp,req,record,warnings));
    }

    @Test void verifiedJointVcfRequiresDqDnAndTrioSamplesButAllowsZeroVariantCalls() throws Exception {
        var samples = List.of("Dad","Mom","Kid");
        var record = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        var request = new DragenOriginal.Request(List.of(),Set.copyOf(samples),true,"vcf","trio");
        vcf("trio.hard-filtered.vcf", samples, false, true, false);
        DragenOriginal.verifyProducts(temp, request, record, warnings);
        assertTrue(warnings.get(0).contains("zero variant records"));
        vcf("trio.hard-filtered.vcf", samples, false, false, true);
        assertThrows(IOException.class, () -> DragenOriginal.verifyProducts(temp,request,record,warnings));
        vcf("trio.hard-filtered.vcf", List.of("Kid"), false, true, true);
        assertThrows(IOException.class, () -> DragenOriginal.verifyProducts(temp,request,record,warnings));
    }

    @Test void missingPrivateRuntimePublishesActionableSkipAndPreservesExistingOutput() throws Exception {
        var output = temp.resolve("skipped analysis");
        var err = new ByteArrayOutputStream();
        try (var stream = new PrintStream(err)) {
            var args = new String[]{"--executable",temp.resolve("absent").toString(),"--out",output.toString()};
            assertEquals(3,DragenOriginal.run("align-call-original",args,stream,stream));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("licensed local DRAGEN"));
            assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"skipped\""));
            assertFalse(Files.exists(output.resolve("results")));
            assertEquals(2,DragenOriginal.run("align-call-original",args,stream,stream));
            assertEquals(0,DragenCli.run(new String[]{"align-call-original","--help","--no-config","--no-log"},stream,stream));
            assertEquals(0,DragenCli.run(new String[]{"joint-trio-original","--help","--no-config","--no-log"},stream,stream));
            assertEquals(2,DragenCli.run(new String[]{"unknown"},stream,stream));
        }
    }
}
