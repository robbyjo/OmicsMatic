package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.jlinalg.workflow.NfcoreEagerCaptureVcf;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class NfcoreEagerCaptureVcfTest {
    @TempDir Path temporary;
    static final NfcoreEagerCaptureVcf.Limits LIMITS=new NfcoreEagerCaptureVcf.Limits(1_000_000,1_000_000,1_000_000,100,1_000_000,10_000);
    static final String HEADER="##fileformat=VCFv4.2\n##GATKCommandLine.UnifiedGenotyper=<ID=UnifiedGenotyper,Version=3.8-1-0-gf15c1c3ef,genotype_likelihoods_model=SNP sample_ploidy=2 output_mode=EMIT_ALL_SITES>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    static final String DATA="r\t1\t.\tA\t.\t.\t.\t.\tGT\t./.\n"
        +"r\t2\t.\tC\tA\t30\tLowQual\t.\tGT:AD:DP:GQ:PL\t0/1:1,2:3:10:10,0,20\n"
        +"r\t3\t.\tG\t.\t.\t.\t.\tGT:AD:DP\t0/0:0:9\n";
    record Tiny(Path reference,Path vcf,Path stats) { }
    Path fixture()throws Exception {return Path.of(getClass().getResource("/org/jlinalg/workflow/eager-capture/SOURCE.json").toURI()).getParent();}
    LinkedHashMap<String,NfcoreEagerCaptureVcf.Input> original(Path fixture) {
        var result=new LinkedHashMap<String,NfcoreEagerCaptureVcf.Input>();
        for(String id:List.of("JK2782","JK2802","QC_VARIANT"))result.put(id,new NfcoreEagerCaptureVcf.Input(fixture.resolve("genotyping/"+id+".unifiedgenotyper.vcf.gz"),fixture.resolve("bcftools/stats/"+id+".vcf.stats")));
        return result;
    }
    Tiny tiny(String data)throws Exception {
        Path folder=Files.createTempDirectory(temporary,"case-");Path ref=folder.resolve("ref.fa"),vcf=folder.resolve("input.vcf"),stats=folder.resolve("stats.txt");
        Files.writeString(ref,">r\nACG\n");Files.writeString(vcf,HEADER+data);writeStats(stats,3,1,2,0);return new Tiny(ref,vcf,stats);
    }
    void writeStats(Path path,long rows,long snps,long noAlt,long multi)throws IOException {
        Files.writeString(path,"# Complete source-style SN table\nSN\t0\tnumber of samples:\t1\nSN\t0\tnumber of records:\t"+rows
            +"\nSN\t0\tnumber of no-ALTs:\t"+noAlt+"\nSN\t0\tnumber of SNPs:\t"+snps
            +"\nSN\t0\tnumber of MNPs:\t0\nSN\t0\tnumber of indels:\t0\nSN\t0\tnumber of others:\t0\nSN\t0\tnumber of multiallelic sites:\t"+multi+"\nSN\t0\tnumber of multiallelic SNP sites:\t"+multi+"\n");
    }
    NfcoreEagerCaptureVcf.Result inspect(Tiny input)throws IOException {return NfcoreEagerCaptureVcf.inspect(input.reference(),Map.of("S",new NfcoreEagerCaptureVcf.Input(input.vcf(),input.stats())),LIMITS);}
    void counter(Map<?,?> expected,Map<String,Long> actual)throws Exception {
        assertEquals(expected.keySet(),actual.keySet());for(var entry:actual.entrySet())assertEquals(integer(expected.get(entry.getKey()),0,Long.MAX_VALUE),entry.getValue().longValue());
    }

    @Test void all50310OriginalRowsMatchIndependentCompleteReferenceCountsAndPayloadDigests()throws Exception {
        Path fixture=fixture();var expected=object(json(fixture.resolve("EXPECTED.json"),1_048_576));var result=NfcoreEagerCaptureVcf.inspect(fixture.resolve("inputs/fasta.fasta"),original(fixture),LIMITS);
        assertEquals(16770,result.referenceBases());assertEquals(1,result.referenceContigs());assertEquals(3,result.samples().size());long rows=0;
        for(var sample:result.samples()) {
            var e=object(object(expected.get("samples")).get(sample.id()));rows+=sample.rows();
            assertEquals(integer(e.get("rows"),0,Long.MAX_VALUE),sample.rows());assertEquals(integer(e.get("snp_rows"),0,Long.MAX_VALUE),sample.snpRows());
            assertEquals(integer(e.get("no_alternate_rows"),0,Long.MAX_VALUE),sample.noAlternateRows());assertEquals(integer(e.get("multiallelic_rows"),0,Long.MAX_VALUE),sample.multiallelicRows());
            assertEquals(integer(e.get("no_call_rows"),0,Long.MAX_VALUE),sample.noCallRows());assertEquals(integer(e.get("missing_quality_rows"),0,Long.MAX_VALUE),sample.missingQualityRows());
            assertEquals(integer(e.get("missing_numeric_tokens"),0,Long.MAX_VALUE),sample.missingNumericTokens());assertEquals(integer(e.get("zero_ad_positive_depth_rows"),0,Long.MAX_VALUE),sample.zeroAdPositiveDepthRows());
            counter(object(e.get("genotypes")),sample.genotypes());counter(object(e.get("filters")),sample.filters());counter(object(e.get("original_bcftools_counts")),sample.originalBcftoolsCounts());
            assertEquals(e.get("ordered_rows_sha256"),sample.orderedRowsSha256());
        }
        assertEquals(50310,rows);assertTrue(result.warnings().stream().anyMatch(s->s.contains("not reference calls")));
        assertTrue(result.warnings().stream().anyMatch(s->s.contains("AD is not repaired")));
        System.out.println("EAGER_ORIGINAL_CAPTURE_COMPLETE_ROWS 50310 SAMPLES 3 REFERENCE_BASES 16770");
    }
    @Test void completeOriginalSyntheticReadsAndCalledSnpRetainTheDeclaredComputationalTruth()throws Exception {
        Path base=fixture();String fasta=Files.readString(base.resolve("inputs/fasta.fasta"));String sequence=String.join("",fasta.lines().filter(s->!s.startsWith(">")).toList()).toUpperCase(Locale.ROOT);assertEquals(16770,sequence.length());
        int reads=0,changed=0;try(var reader=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(base.resolve("inputs/QC_VARIANT.complete-windows.fastq.gz"))),StandardCharsets.UTF_8))) {
            for(String header;(header=reader.readLine())!=null;) {
                String actual=reader.readLine(),plus=reader.readLine(),quality=reader.readLine();assertEquals("@QCVAR_"+reads,header);assertEquals("+",plus);assertEquals("I".repeat(75),quality);
                String wanted=sequence.substring(reads,reads+75);if(reads<=1000&&1000<reads+75){int i=1000-reads;wanted=wanted.substring(0,i)+'A'+wanted.substring(i+1);changed++;}
                assertEquals(wanted,actual);reads++;
            }
        }assertEquals(16696,reads);assertEquals(75,changed);assertEquals('T',sequence.charAt(1000));
        try(var reader=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(base.resolve("genotyping/QC_VARIANT.unifiedgenotyper.vcf.gz"))),StandardCharsets.UTF_8))) {
            String selected=null;for(String line;(line=reader.readLine())!=null;)if(!line.startsWith("#")&&line.split("\t",3)[1].equals("1001"))selected=line;
            assertNotNull(selected);String[] f=selected.split("\t");assertEquals("T",f[3]);assertEquals("A",f[4]);var data=new LinkedHashMap<String,String>();String[] keys=f[8].split(":"),values=f[9].split(":");for(int i=0;i<keys.length;i++)data.put(keys[i],values[i]);
            assertEquals("1/1",data.get("GT"));assertEquals("0,73",data.get("AD"));assertEquals("73",data.get("DP"));
        }
    }
    @Test void noCallsAndZeroAdWithPositiveDpRemainLiteral()throws Exception {
        var result=inspect(tiny(DATA));var sample=result.samples().get(0);assertEquals(1,sample.noCallRows());assertEquals(1,sample.zeroAdPositiveDepthRows());
        assertEquals(1,sample.genotypes().get("./."));assertEquals(2,sample.missingQualityRows());assertEquals(Map.of(".",2L,"LowQual",1L),sample.filters());
    }
    @Test void declaredSampleNamesCannotBeRepairedOrSubstituted()throws Exception {
        var input=tiny(DATA);assertThrows(IOException.class,()->NfcoreEagerCaptureVcf.inspect(input.reference(),Map.of("REPAIRED",new NfcoreEagerCaptureVcf.Input(input.vcf(),input.stats())),LIMITS));
    }
    @Test void lateRefMismatchIsRejectedAfterTheWholeEarlierPopulation()throws Exception {
        Path base=fixture(),bad=temporary.resolve("late.vcf");String raw;
        try(var in=new GZIPInputStream(Files.newInputStream(base.resolve("genotyping/JK2782.unifiedgenotyper.vcf.gz")))){raw=new String(in.readAllBytes(),StandardCharsets.UTF_8);}
        int start=raw.lastIndexOf('\n',raw.length()-2)+1;String[] row=raw.substring(start).stripTrailing().split("\t",-1);row[3]=row[3].equals("A")?"C":"A";Files.writeString(bad,raw.substring(0,start)+String.join("\t",row)+"\n");
        assertThrows(IOException.class,()->NfcoreEagerCaptureVcf.inspect(base.resolve("inputs/fasta.fasta"),Map.of("JK2782",new NfcoreEagerCaptureVcf.Input(bad,base.resolve("bcftools/stats/JK2782.vcf.stats"))),LIMITS));
    }
    @Test void truncatedDuplicateAndReorderedCompletePositionsAreRejected()throws Exception {
        for(String data:List.of(DATA.substring(0,DATA.lastIndexOf("r\t3")),DATA.replace("r\t3\t","r\t2\t"),DATA.replace("r\t1\t","r\t2\t")))assertThrows(IOException.class,()->inspect(tiny(data)));
    }
    @Test void alleleIndicesPartialCallsAndPloidyAreNotRepaired()throws Exception {
        for(String gt:List.of("0/2","0/.","1","0/1/1","-1/1"))assertThrows(IOException.class,()->inspect(tiny(DATA.replace("0/1:1,2",gt+":1,2"))));
    }
    @Test void adAndPlCardinalitiesAndNumericDomainsAreChecked()throws Exception {
        for(String value:List.of("0/1:1:3:10:10,0,20","0/1:1,2:NaN:10:10,0,20","0/1:1,2:3:10:10,0,20,30","0/1:1,2:3:10:10,-1,20"))
            assertThrows(IOException.class,()->inspect(tiny(DATA.replace("0/1:1,2:3:10:10,0,20",value))));
    }
    @Test void multiallelicDiploidShapeUsesAllAllelesWithoutSplittingRows()throws Exception {
        var input=tiny(DATA.replace("\tC\tA\t30", "\tC\tA,G,T\t30").replace("0/1:1,2:3:10:10,0,20","1/2:1,2,3,4:10:10:0,1,2,3,4,5,6,7,8,9"));writeStats(input.stats(),3,1,2,1);
        var result=inspect(input).samples().get(0);assertEquals(3,result.rows());assertEquals(1,result.multiallelicRows());assertEquals(1,result.genotypes().get("1/2"));
    }
    @Test void missingNumericComponentsAreRetainedAndCounted()throws Exception {
        var result=inspect(tiny(DATA.replace("0/1:1,2:3:10:10,0,20","0/1:.,2:.:.:.,0,20"))).samples().get(0);assertEquals(4,result.missingNumericTokens());assertEquals(1,result.genotypes().get("0/1"));
    }
    @Test void unsupportedHeadersCannotMatchNumericOrModelPrefixes()throws Exception {
        for(String header:List.of(HEADER.replace("sample_ploidy=2","sample_ploidy=20"),HEADER.replace("genotype_likelihoods_model=SNP","genotype_likelihoods_model=SNP_EXTRA"),HEADER.replace("3.8-1-0-gf15c1c3ef","3.5-0-g36282e4"))) {
            var input=tiny(DATA);Files.writeString(input.vcf(),header+DATA);assertThrows(NfcoreEagerCaptureVcf.UnsupportedProfileException.class,()->inspect(input));
        }
    }
    @Test void duplicateFormatFieldsAndHeaderAfterDataAreRefused()throws Exception {
        assertThrows(IOException.class,()->inspect(tiny(DATA.replace("GT:AD:DP:GQ:PL","GT:AD:DP:GT:PL"))));
        assertThrows(IOException.class,()->inspect(tiny(DATA+"##corrupt=late\n")));
        var input=tiny(DATA);Files.writeString(input.vcf(),"##fileformat=VCFv4.2\n"+HEADER+DATA);
        var failure=assertThrows(IOException.class,()->inspect(input));assertFalse(failure instanceof NfcoreEagerCaptureVcf.UnsupportedProfileException);
    }
    @Test void nonfiniteAndNondecimalQualCannotBecomeValidNumbers()throws Exception {
        for(String quality:List.of("NaN","Infinity","-1","-1e-9999","0x1p4","1e999"))assertThrows(IOException.class,()->inspect(tiny(DATA.replace("\t30\tLowQual","\t"+quality+"\tLowQual"))));
    }
    @Test void originalBcftoolsSummaryMustBeCompleteUniqueAndConsistent()throws Exception {
        for(String replacement:List.of("SN\t0\tnumber of records:\t2\n","SN\t0\tnumber of samples:\t1\nSN\t0\tnumber of samples:\t1\n")) {
            var input=tiny(DATA);Files.writeString(input.stats(),replacement);assertThrows(IOException.class,()->inspect(input));
        }
    }
    @Test void everyReferenceContigMustRemainPresentInSourceOrder()throws Exception {
        var input=tiny(DATA);Files.writeString(input.reference(),">r\nACG\n>s\nTT\n");
        assertThrows(IOException.class,()->inspect(input));
        Files.writeString(input.vcf(),HEADER+DATA+"s\t1\t.\tT\t.\t.\t.\t.\tGT\t./.\ns\t2\t.\tT\t.\t.\t.\t.\tGT\t0/0\n");writeStats(input.stats(),5,1,4,0);
        var report=inspect(input);assertEquals(2,report.referenceContigs());assertEquals(5,report.referenceBases());assertEquals(5,report.samples().get(0).rows());
    }
    @Test void completeReferenceRowsStatsAndCohortCapacitiesRefuseWithoutSubsets()throws Exception {
        var input=tiny(DATA);var cohort=Map.of("S",new NfcoreEagerCaptureVcf.Input(input.vcf(),input.stats()));
        for(var limits:List.of(new NfcoreEagerCaptureVcf.Limits(2,100,100,10,10000,100),new NfcoreEagerCaptureVcf.Limits(100,2,100,10,10000,100),new NfcoreEagerCaptureVcf.Limits(100,100,2,10,10000,100),new NfcoreEagerCaptureVcf.Limits(100,100,100,10,128,100)))
            assertThrows(IOException.class,()->NfcoreEagerCaptureVcf.inspect(input.reference(),cohort,limits));
        assertThrows(IllegalArgumentException.class,()->new NfcoreEagerCaptureVcf.Limits(1,1,1,0,128,1));
    }
    @Test void gzipTruncationAndInterruptionDoNotProduceACompletedAssessment()throws Exception {
        var input=tiny(DATA);Path gzip=temporary.resolve("bad.gz");try(var out=new GZIPOutputStream(Files.newOutputStream(gzip))){out.write(Files.readAllBytes(input.vcf()));}
        byte[] raw=Files.readAllBytes(gzip);Files.write(gzip,Arrays.copyOf(raw,raw.length-5));assertThrows(IOException.class,()->NfcoreEagerCaptureVcf.inspect(input.reference(),Map.of("S",new NfcoreEagerCaptureVcf.Input(gzip,input.stats())),LIMITS));
        try{Thread.currentThread().interrupt();assertThrows(IOException.class,()->inspect(input));}finally{Thread.interrupted();}
    }
    @Test void cliChecksTheWholeOriginalCohortAndKeepsComponentScope()throws Exception {
        Path base=fixture(),request=temporary.resolve("request.json"),out=temporary.resolve("audit");writeRequest(request,base);var errors=new ByteArrayOutputStream();
        assertEquals(0,NfcoreEagerCaptureAuditCli.run(new String[]{"--request",request.toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(errors)));
        var report=object(json(out.resolve("audit.json"),4_194_304));assertEquals(3,list(report.get("samples")).size());assertEquals(false,report.get("original_runtime_executed"));assertEquals(false,report.get("full_eager_workflow_admitted"));
        assertTrue(Files.exists(out.resolve("COMPONENT_COMPLETED.json")));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("AD is not repaired"));
        byte[] before=Files.readAllBytes(out.resolve("audit.json"));assertEquals(2,NfcoreEagerCaptureAuditCli.run(new String[]{"--request",request.toString(),"--out",out.toString()},System.out,System.err));assertArrayEquals(before,Files.readAllBytes(out.resolve("audit.json")));
    }
    @Test void cliMissingInputsSkipAndInvalidDataFailWithProminentActions()throws Exception {
        Path base=fixture(),request=temporary.resolve("request.json");writeRequest(request,base);var d=new LinkedHashMap<String,Object>();
        for(var entry:object(json(request,4_194_304)).entrySet())d.put(text(entry.getKey()),entry.getValue());d.put("reference",temporary.resolve("missing.fa").toString());Files.writeString(request,NextflowJson.json(d));Path out=temporary.resolve("skip");var errors=new ByteArrayOutputStream();
        assertEquals(3,NfcoreEagerCaptureAuditCli.run(new String[]{"--request",request.toString(),"--out",out.toString()},System.out,new PrintStream(errors)));assertTrue(errors.toString().contains("REQUIRED ACTION"));assertFalse(Files.exists(out.resolve("COMPONENT_COMPLETED.json")));assertTrue(Files.readString(out.resolve("FAILURE.json")).contains("SKIP3"));
        Files.writeString(request,"{}");Path failed=temporary.resolve("failure");assertEquals(2,NfcoreEagerCaptureAuditCli.run(new String[]{"--request",request.toString(),"--out",failed.toString()},System.out,System.err));assertFalse(Files.exists(failed.resolve("COMPONENT_COMPLETED.json")));assertTrue(Files.readString(failed.resolve("FAILURE.json")).contains("FAIL2"));
    }
    void writeRequest(Path path,Path base)throws Exception {
        var samples=new ArrayList<Map<String,Object>>();for(var e:original(base).entrySet())samples.add(Map.of("id",e.getKey(),"vcf",e.getValue().vcf().toString(),"original_bcftools_stats",e.getValue().originalBcftoolsStats().toString()));
        writeJson(path,Map.of("schema_version",1,"reference",base.resolve("inputs/fasta.fasta").toString(),"samples",samples,"maximum_file_bytes",100_000_000,
            "limits",Map.of("maximum_reference_bases",1000000,"maximum_rows_per_sample",1000000,"maximum_stats_lines",1000000,"maximum_samples",100,"maximum_line_characters",1000000,"maximum_header_lines",10000)));
    }
}
