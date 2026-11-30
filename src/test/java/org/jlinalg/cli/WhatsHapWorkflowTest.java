/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Portable source contracts; real original execution is qualified separately. */
class WhatsHapWorkflowTest {
    @TempDir Path temporary;
    @SuppressWarnings("unchecked")
    private static Map<String,Object> map(Object value) { return (Map<String,Object>)value; }
    private Map<String,Object> request() throws Exception {
        var d=map(SimpleJson.parse(NextflowFiles.utf8(WhatsHapRuntime.asset("request-example.json"))));d.put("runtime_binding",temporary.resolve("runtime-binding.json").toString());
        var row=task(d);row.put("variants",temporary.resolve("variants.vcf").toString());var ref=map(row.get("reference"));ref.put("fasta",temporary.resolve("reference.fa").toString());ref.put("fai",temporary.resolve("reference.fa.fai").toString());
        var alignment=map(((List<?>)row.get("alignments")).get(0));alignment.put("file",temporary.resolve("sample.bam").toString());alignment.put("index",temporary.resolve("sample.bam.bai").toString());return d;
    }
    private static <T extends Throwable> void rejects(Map<String,Object> d,Class<T> type) {assertThrows(type,()->WhatsHapRequest.parse(d));}
    private static Map<String,Object> task(Map<String,Object> request) { return map(((List<?>)request.get("tasks")).get(0)); }
    @Test void completeExampleRetainsScientificOptionsAndExplicitMode() throws Exception {
        var request=WhatsHapRequest.parse(request());assertEquals(WhatsHapRequest.Operation.PHASE_AND_HAPLOTAG,request.operation());assertEquals(15,request.tasks().get(0).phase().downsampling());assertEquals(50000,request.tasks().get(0).tag().linkedDistance());assertFalse(request.tasks().get(0).phase().ignoreReadGroups());
        assertEquals(WhatsHapRequest.ReferencePolicy.REQUIRE_MATCH,request.referencePolicy());
    }
    @Test void duplicateLateTasksAndAlignmentCapacityNeverReturnAPrefix() throws Exception {
        var d=request();var first=task(d);d.put("tasks",List.of(first,first));rejects(d,IOException.class);
        d=request();var row=task(d);row.put("alignments",List.of(map(((List<?>)row.get("alignments")).get(0)),map(((List<?>)row.get("alignments")).get(0))));var repeated=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(repeated));
        d=request();var last=new LinkedHashMap<>(task(d));last.put("id","last");d.put("tasks",List.of(task(d),last));map(d.get("limits")).put("tasks",1);var limited=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(limited));
    }
    @Test void sourceMaximumCoverageAndExactBooleanTypesAreNotCoerced() throws Exception {
        for(Object value:List.of(24,0,"15",15.0)) {var d=request();map(task(d).get("phase_options")).put("internal_downsampling",value);assertThrows(IOException.class,()->WhatsHapRequest.parse(d));}
        var d=request();map(task(d).get("phase_options")).put("ignore_read_groups","false");assertThrows(IOException.class,()->WhatsHapRequest.parse(d));
    }
    @Test void unsupportedVersionsAndGenotypeChangingModesAreExplicitlyUnavailable() throws Exception {
        var d=request();d.put("edition","2.9");rejects(d,NextflowProcess.Unavailable.class);
        d=request();d.put("genotype_policy","DISTRUST_GT");var changed=d;assertThrows(NextflowProcess.Unavailable.class,()->WhatsHapRequest.parse(changed));
    }
    @Test void selectorsAndUnusedScientificSettingsCannotEnterTheInvocation() throws Exception {
        var d=request();task(d).put("regions",List.of("chr1"));rejects(d,IOException.class);
        d=request();d.put("operation","HAPLOTAG");var unused=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(unused));task(d).put("phase_options",null);assertFalse(WhatsHapRequest.parse(d).operation().phase());
    }
    @Test void explicitReferenceAndIndexTransportCouplingAreRequired() throws Exception {
        var d=request();var alignment=map(((List<?>)task(d).get("alignments")).get(0));alignment.put("format","CRAM");alignment.put("index_format","CRAI");task(d).put("reference",null);rejects(d,NextflowProcess.Unavailable.class);
        d=request();map(((List<?>)task(d).get("alignments")).get(0)).put("index_format","CRAI");var bad=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(bad));
    }
    @Test void literalTaskLabelsArePreservedAsLabelsRatherThanOutputPaths() throws Exception {
        var d=request();task(d).put("id","cohort / literal α");assertEquals("cohort / literal α",WhatsHapRequest.parse(d).tasks().get(0).id());
        d=request();task(d).put("id","bad\nlabel");var bad=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(bad));
    }
    @Test void emptyCohortsAndUnknownProcessFieldsRefuseAdmission() throws Exception {
        var d=request();d.put("tasks",List.of());rejects(d,IOException.class);
        d=request();map(map(d.get("limits")).get("process")).put("shell","arbitrary");var bad=d;assertThrows(IOException.class,()->WhatsHapRequest.parse(bad));
    }
    private Path phaseList(String suffix) throws IOException {
        Path file=temporary.resolve(UUID.randomUUID()+".tsv");Files.writeString(file,"#readname\tsource_id\tsample\tphaseset\thaplotype\tcovered_variants\tfirst_variant_pos\tlast_variant_pos\n"+suffix);return file;
    }
    @Test void originalZeroBasedPhaseReadLabelsAndDuplicateNamesAreRetained() throws Exception {
        Path file=phaseList("same\t0\tliteral sample\t41\t1\t4\t41\t160\nsame\t1\tliteral sample\t41\t0\t3\t56\t160\n");
        assertEquals(2,WhatsHapTables.phase(file,List.of("literal sample"),2,2,1000,()->{}));assertThrows(IOException.class,()->WhatsHapTables.phase(file,List.of("literal sample"),2,1,1000,()->{}));
    }
    @Test void lateUnknownSamplesSourcesAndMalformedIntegersRefuseReports() throws Exception {
        for(String row:List.of("r\t0\trenamed\t1\t0\t1\t1\t1\n","r\t2\ts\t1\t0\t1\t1\t1\n","r\t0\ts\t1\t2\t1\t1\t1\n","r\t0\ts\t1\t0\t1\t2\t1\n")) {
            Path file=phaseList("valid\t0\ts\t1\t1\t1\t1\t1\n"+row);assertThrows(IOException.class,()->WhatsHapTables.phase(file,List.of("s"),1,10,1000,()->{}));
        }
    }
    @Test void phaseReportChecksUtf8AndWholeLineCapacity() throws Exception {
        Path file=phaseList("");assertEquals(0,WhatsHapTables.phase(file,List.of("s"),1,0,1000,()->{}));Files.write(file,new byte[]{(byte)0xc3,0x28},StandardOpenOption.APPEND);assertThrows(IOException.class,()->WhatsHapTables.phase(file,List.of("s"),1,100,1000,()->{}));
        Path longLine=phaseList("r".repeat(1001));assertThrows(IOException.class,()->WhatsHapTables.phase(longLine,List.of("s"),1,100,1000,()->{}));
    }
    @Test void haplotagListMatchesEveryOrderedPrimaryRecordIncludingUntagged() throws Exception {
        var h=new SAMFileHeader();h.setSequenceDictionary(new SAMSequenceDictionary(List.of(new SAMSequenceRecord("chr1",100))));
        Path bam=temporary.resolve("tagged.bam");try(var writer=new SAMFileWriterFactory().makeBAMWriter(h,true,bam)) {
            for(int i=0;i<2;i++){var r=new SAMRecord(h);r.setReadName("same");r.setReferenceName("chr1");r.setAlignmentStart(1+10*i);r.setCigarString("1M");r.setReadString("A");r.setBaseQualityString("I");if(i==0){r.setAttribute("HP",2);r.setAttribute("PS",0);}writer.addAlignment(r);}
        }
        Path list=temporary.resolve("tags.tsv");String original="#readname\thaplotype\tphaseset\tchromosome\nsame\tH2\t0\tchr1\nsame\tnone\tnone\tchr1\n";Files.writeString(list,original);
        assertEquals(2,WhatsHapTables.haplotag(list,bam,2,1000,()->{}));Files.writeString(list,original.replace("H2","H1"));assertThrows(IOException.class,()->WhatsHapTables.haplotag(list,bam,10,1000,()->{}));Files.writeString(list,original+"extra\tnone\tnone\tchr1\n");assertThrows(IOException.class,()->WhatsHapTables.haplotag(list,bam,10,1000,()->{}));
    }
    private byte[] gz(String text) throws IOException {var bytes=new ByteArrayOutputStream();try(var gzip=new GZIPOutputStream(bytes)){gzip.write(text.getBytes(StandardCharsets.UTF_8));}return bytes.toByteArray();}
    @Test void wholeDecodedTransportPreservesAllMembersAndLiteralBytes() throws Exception {
        Path compressed=temporary.resolve("input.gz"),plain=temporary.resolve("plain");var bytes=new ByteArrayOutputStream();bytes.write(gz("first\r\n"));bytes.write(gz("literal α\n"));Files.write(compressed,bytes.toByteArray());
        var pin=WhatsHapTransport.decoded(compressed,plain,1000,()->{});assertEquals("first\r\nliteral α\n",Files.readString(plain));assertEquals(pin,WhatsHapTransport.decoded(plain,null,1000,()->{}));
    }
    @Test void lateGzipCorruptionAndDecodedCapacityRefuseTransport() throws Exception {
        Path file=temporary.resolve("bad.gz");byte[] original=gz("whole");Files.write(file,Arrays.copyOf(original,original.length-1));assertThrows(IOException.class,()->WhatsHapTransport.decoded(file,null,1000,()->{}));Files.write(file,original);assertThrows(IOException.class,()->WhatsHapTransport.decoded(file,null,4,()->{}));
        Files.write(file,new byte[]{1},StandardOpenOption.APPEND);assertThrows(IOException.class,()->WhatsHapTransport.decoded(file,null,1000,()->{}));
    }
    @Test void completeReferenceCheckingRejectsLiteralMismatchAndKeepsOriginalBytes() throws Exception {
        Path fasta=temporary.resolve("ref.fa");Files.writeString(fasta,">chr1\nACGT\n");htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta,true);var dictionary=Strelka2Inputs.reference(fasta,Path.of(fasta+".fai"));
        Path vcf=temporary.resolve("input.vcf");String valid="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nchr1\t2\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n";Files.writeString(vcf,valid);
        var limits=new WhatsHapVariants.Limits(10000,10000,100,100,10,1000,100,10000,100,100,100);
        assertEquals(1,WhatsHapVariants.inspectReference(vcf,fasta,dictionary,limits,()->{}).variants());assertEquals(valid,Files.readString(vcf));Files.writeString(vcf,valid.replace("\tC\tT","\tA\tT"));assertThrows(IOException.class,()->WhatsHapVariants.inspectReference(vcf,fasta,dictionary,limits,()->{}));
    }
    @Test void setupExportDoesNotInstallOrRunAnalysisAndPreservesExactAssets() throws Exception {
        Path out=temporary.resolve("export");var bytes=new ByteArrayOutputStream();int code=WhatsHapToolsCli.run(new String[]{"--export-setup",out.toString()},new PrintStream(bytes),new PrintStream(bytes));assertEquals(0,code,bytes.toString());assertFalse(Files.exists(out.resolve("COMPLETED.json")));
        for(String name:List.of("PROFILES.json","prepare_runtime.py","workflow_transport.py","request-example.json","LICENSE-WhatsHap.txt"))assertArrayEquals(WhatsHapRuntime.asset(name),Files.readAllBytes(out.resolve(name)));
    }
    @Test void invalidRequestWritesProminentFailureWithoutCompletion() throws Exception {
        Path input=temporary.resolve("bad.json"),out=temporary.resolve("failed");Files.writeString(input,"{invalid}");var bytes=new ByteArrayOutputStream();assertEquals(2,WhatsHapToolsCli.run(new String[]{"--request",input.toString(),"--out",out.toString()},new PrintStream(bytes),new PrintStream(bytes)));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2 - NO COMPLETE RESULT"));assertTrue(Files.exists(out.resolve("FAILURE.json")));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
    }
    @Test void outputDirectoryMustBeNewAndHelpCreatesNothing() throws Exception {
        var bytes=new ByteArrayOutputStream();assertEquals(0,WhatsHapToolsCli.run(new String[]{"--help"},new PrintStream(bytes),new PrintStream(bytes)));assertTrue(bytes.toString().contains("SKIP3/exit3"));
        assertEquals(2,WhatsHapToolsCli.run(new String[]{"--export-setup",temporary.toString()},new PrintStream(bytes),new PrintStream(bytes)));assertFalse(Files.exists(temporary.resolve("FAILURE.json")));
    }
    @Test void referenceDisagreementsAreReportedCompletelyWithoutAlleleRepair() throws Exception {
        Path fasta=temporary.resolve("disagree.fa");Files.writeString(fasta,">chr1\nACGT\n");htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta,true);var dictionary=Strelka2Inputs.reference(fasta,Path.of(fasta+".fai"));
        Path vcf=temporary.resolve("disagree.vcf"),report=temporary.resolve("mismatches.tsv");String original="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nchr1\t2\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n";Files.writeString(vcf,original);
        var limits=new WhatsHapVariants.Limits(10000,10000,100,100,10,1000,100,10000,100,100,100);
        var result=WhatsHapVariants.inspectReference(vcf,fasta,dictionary,limits,false,report,1,()->{});assertEquals(1,result.checkedRows());assertEquals(1,result.mismatchRows());assertEquals(original,Files.readString(vcf));assertTrue(Files.readString(report).contains("chr1\t2\tA\tC"));
        assertThrows(IOException.class,()->WhatsHapVariants.inspectReference(vcf,fasta,dictionary,limits,false,temporary.resolve("no-prefix.tsv"),0,()->{}));
    }
    @Test void referencePolicyIsExplicitAndUnknownValuesAreNotDefaulted() throws Exception {
        var d=request();d.put("reference_allele_policy","REPORT_AND_PRESERVE");assertEquals(WhatsHapRequest.ReferencePolicy.REPORT_AND_PRESERVE,WhatsHapRequest.parse(d).referencePolicy());d.put("reference_allele_policy","repair");rejects(d,IOException.class);
    }
}
