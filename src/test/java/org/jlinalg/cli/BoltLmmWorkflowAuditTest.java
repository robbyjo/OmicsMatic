/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.DeflaterOutputStream;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class BoltLmmWorkflowAuditTest {
    @TempDir Path temporary;
    private Path root() throws IOException { return temporary.toRealPath(); }

    @Test void everyOriginalAssociationRowHasSourceConsistentEffectAndProbabilityDisplays() throws Exception {
        long rows=0,pairs=0;int cases=0;
        for(String edition:List.of("2.1","2.3.4")) {
            String name="/org/jlinalg/omics/bolt-lmm/ORIGINAL-"+edition+".json.gz";
            try(var stream=getClass().getResourceAsStream(name)) {
                assertNotNull(stream);byte[] raw;
                try(var gzip=new GZIPInputStream(stream)){raw=gzip.readNBytes(33_554_433);assertTrue(raw.length<=33_554_432);}
                var fixture=object(SimpleJson.parse(utf8(raw)));assertEquals(edition,fixture.get("edition"));
                var original=object(fixture.get("cases"));assertEquals(4,original.size());
                for(var caseEntry:original.entrySet()) {
                    cases++;var tables=object(caseEntry.getValue());assertEquals(Set.of("bed.stats","dosage.stats","impute.stats"),tables.keySet());
                    for(var table:tables.entrySet()) {
                        String[] lines=text(table.getValue()).split("\n");var header=List.of(lines[0].split("\\s+"));
                        for(int i=1;i<lines.length;i++) {
                            String[] fields=lines[i].split("\\s+");assertEquals(header.size(),fields.length);
                            for(String model:List.of("LINREG","BOLT_LMM_INF","BOLT_LMM")) {
                                int statistic=header.indexOf("CHISQ_"+model),p=header.indexOf("P_"+model);
                                if(statistic<0)continue;
                                try {BoltLmmWorkflowAudit.probability(fields[p],fields[statistic],edition);}
                                catch(IOException invalid){throw new AssertionError(edition+"/"+caseEntry.getKey()+"/"+table.getKey()+"/"+fields[0]+"/"+model,invalid);}pairs++;
                            }
                            try {assertEquals("finite-source-effect",BoltLmmWorkflowAudit.effectState(fields[header.indexOf("BETA")],fields[header.indexOf("SE")],fields[header.indexOf("CHISQ_BOLT_LMM_INF")],edition));}
                            catch(IOException invalid){throw new AssertionError(edition+"/"+caseEntry.getKey()+"/"+table.getKey()+"/"+fields[0],invalid);}rows++;
                        }
                    }
                }
            }
        }
        assertEquals(8,cases);assertEquals(33260,rows);assertEquals(91460,pairs);
    }

    @Test void wrongProbabilityEffectAndModernZeroTailAreRefused() throws Exception {
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.probability("0.5","100","2.3.4"));
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.effectState("1","1","100","2.1"));
        BoltLmmWorkflowAudit.probability("0.0E+00","4000","2.1");
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.probability("0.0E+00","4000","2.3.4"));
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.probability("0.0E+00","10","2.1"));
        BoltLmmWorkflowAudit.probability("1.0E+00","-1e+09","2.1");
        assertEquals("source-bad-snp-projected-norm-below0.1",BoltLmmWorkflowAudit.effectState("-1234","-nan","-1e+09","2.1"));
        assertEquals("source-bad-snp-projected-norm-below0.1",BoltLmmWorkflowAudit.effectState("0","nan","-1e+09","2.3.4"));
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.effectState("1234","nan","-1e+09","2.3.4"));
        assertEquals("source-zero-score-undefined-effect",BoltLmmWorkflowAudit.effectState("nan","-nan","0","2.3.4"));
    }

    @Test void edition21CountsMissingNonmodelGenotypesWhile234CountsModelOnly() throws Exception {
        var first=cohort("2.1");var second=cohort("2.3.4");
        var a=BoltLmmWorkflowInputs.census(first,first.jobs().get(0));var b=BoltLmmWorkflowInputs.census(second,second.jobs().get(0));
        assertEquals(5,a.genotypeSamples());assertEquals(6,b.genotypeSamples());
        assertEquals(3,a.samples().get(0).missing);assertEquals(1,b.samples().get(0).missing);
        assertFalse(a.samples().get(0).used());assertTrue(b.samples().get(0).used());
        assertEquals(0.1,a.variants().get("bed").get(0).freq,1e-15);
        assertEquals(0.25,b.variants().get("bed").get(0).freq,1e-15);
    }

    @Test void missingPhenotypesAndCovariatesChangeTheCompleteSampleMaskWithoutReordering() throws Exception {
        var r=cohort("2.3.4");var raw=BoltLmmWorkflowData.map(r.raw());var job=BoltLmmWorkflowData.map(r.jobs().get(0));
        Path cov=root().resolve("covariates.txt");Files.writeString(cov,"FID IID AGE\nF0 I0 NA\nF1 I1 1\nF2 I2 2\nF3 I3 3\nF4 I4 4\nF5 I5 5\n");
        var conf=new LinkedHashMap<String,Object>();conf.put("file",cov.toString());conf.put("categorical",List.of());conf.put("quantitative",List.of("AGE"));conf.put("missing_indicators",false);
        job.put("covariates",conf);raw.put("jobs",List.of(job));r=BoltLmmWorkflowData.request(raw,null);
        assertEquals(5,BoltLmmWorkflowInputs.census(r,r.jobs().get(0)).usedSamples());
        conf.put("missing_indicators",true);r=BoltLmmWorkflowData.request(raw,null);
        assertEquals(6,BoltLmmWorkflowInputs.census(r,r.jobs().get(0)).usedSamples());
    }

    @Test void historicalNonautosomalPlinkCodesAreRetainedInTheLedgerAndExcludedBySource21() throws Exception {
        var r=cohort("2.1");Path bim=root().resolve("cohort-2.1.bim"),bed=root().resolve("cohort-2.1.bed");
        Files.writeString(bim,"X sx 0 10 A G\nY sy 0 20 A G\nXY sxy 0 30 A G\nMT smt 0 40 A G\n",StandardOpenOption.APPEND);
        Files.write(bed,new byte[8],StandardOpenOption.APPEND);
        var snapshot=BoltLmmWorkflowInputs.census(r,r.jobs().get(0));var variants=snapshot.variants().get("bed");
        assertEquals(8,variants.size());for(int i=4;i<8;i++){assertEquals(23+i-4,variants.get(i).chromosome);assertEquals("source21-nonautosomal-exclusion",variants.get(i).reason);assertFalse(variants.get(i).included());}
    }

    @Test void bgenMissingnessUsesOriginalGlobalImputedMeanBeforeSelectedSampleFrequency() throws Exception {
        var r=cohort("2.3.4");Path bgen=root().resolve("genotypes.bgen"),sample=root().resolve("samples.sample");
        Files.write(bgen,bgen());Files.writeString(sample,"ID_1 ID_2 missing\n0 0 0\nF0 I0 0\nF1 I1 0\nF2 I2 0\nF3 I3 0\nF4 I4 0\nF5 I5 0\n");
        Path pheno=root().resolve("phenotypes-2.3.4.txt");Files.writeString(pheno,"FID IID Y\nF0 I0 1\nF1 I1 NA\nF2 I2 3\nF3 I3 4\nF4 I4 5\nF5 I5 6\n");
        var raw=BoltLmmWorkflowData.map(r.raw());var job=BoltLmmWorkflowData.map(r.jobs().get(0));
        job.put("bgen",Map.of("files",List.of(Map.of("file",bgen.toString(),"sample",sample.toString())),"minimum_maf",0,"minimum_info",0));raw.put("jobs",List.of(job));
        r=BoltLmmWorkflowData.request(raw,null);var census=BoltLmmWorkflowInputs.census(r,r.jobs().get(0));
        var v=census.variants().get("bgen").get(0);assertEquals("bg",v.id);assertEquals(0.48,v.freq,1e-15);assertEquals(1,v.info);assertEquals(0,v.missing);assertTrue(v.included());
    }

    @Test void missingInputUnknownParameterAndHistoricalBgenHaveExplicitDifferentFailureKinds() throws Exception {
        var r=cohort("2.1");var raw=BoltLmmWorkflowData.map(r.raw());var job=BoltLmmWorkflowData.map(r.jobs().get(0));
        job.put("options",Map.of("unrecognizedFlag",true));raw.put("jobs",List.of(job));
        assertThrows(BoltLmmWorkflowData.Unavailable.class,()->BoltLmmWorkflowData.request(raw,null));
        job.put("options",Map.of("maxIters",0));assertThrows(IOException.class,()->BoltLmmWorkflowData.request(raw,null));
        job.put("options",Map.of());job.put("bgen",Map.of("files",List.of(Map.of("file",root().resolve("input.bgen").toString(),"sample",root().resolve("input.sample").toString())),"minimum_maf",0,"minimum_info",0));
        assertThrows(BoltLmmWorkflowData.Unavailable.class,()->BoltLmmWorkflowData.request(raw,null));
        Files.delete(root().resolve("cohort-2.1.bed"));
        assertThrows(BoltLmmWorkflowData.Unavailable.class,()->BoltLmmWorkflowInputs.census(r,r.jobs().get(0)));
    }

    @Test void nonconvergenceIsRejectedEvenWhenTheOriginalTraceHasNoWarning() throws Exception {
        var r=cohort("2.3.4");var snapshot=BoltLmmWorkflowInputs.census(r,r.jobs().get(0));Path folder=root().resolve("trace");Files.createDirectories(folder.resolve("worker"));
        String header="BOLT-LMM, v2.3.4\nTotal indivs after QC: 6\nNumber of indivs with no missing phenotype(s) to use: 6\n";
        String cg="  iter 1:  time=0.00  rNorms/orig: (0.1,0.2)  res2s: 1..1\n";
        Files.writeString(folder.resolve("worker/stdout.log"),header+cg+"Total elapsed time for analysis = 1 sec\n");Files.writeString(folder.resolve("worker/stderr.log"),"");
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.log(folder,"2.3.4","retain-source-warnings",snapshot,1));
        Files.writeString(folder.resolve("worker/stdout.log"),header+cg+"  Converged at iter 1: rNorms/orig all < CGtol=0.0005\nTotal elapsed time for analysis = 1 sec\n");
        assertEquals(1,BoltLmmWorkflowAudit.log(folder,"2.3.4","retain-source-warnings",snapshot,500).get("complete_cg_blocks"));
        Files.writeString(folder.resolve("worker/stderr.log"),"WARNING: Secant iteration for h2 estimation may not have converged\n");
        assertThrows(IOException.class,()->BoltLmmWorkflowAudit.log(folder,"2.3.4","retain-source-warnings",snapshot,500));
    }

    @Test void packagedResourcesMatchPreparationSourceAndBothOriginalControlProviders() throws Exception {
        assertArrayEquals(Files.readAllBytes(Path.of("tools/literature/bolt_lmm/prepare_reference_runtime.py")),BoltLmmWorkflowRuntime.resource("prepare_reference_runtime.py"));
        var qualification=object(json(Path.of("docs/literature/bolt-lmm-workflow-development/ORIGINAL-PROVIDERS.json").toAbsolutePath(),1_048_576));
        for(Object row:object(qualification.get("providers")).values())BoltLmmWorkflowRuntime.build(object(row).get("original_build_record"));
        if(!System.getProperty("os.name").equals("Linux"))assertThrows(BoltLmmWorkflowData.Unavailable.class,BoltLmmWorkflowRuntime::system);
    }

    private BoltLmmWorkflowData.Request cohort(String edition) throws Exception {
        Path root=root();String suffix="-"+edition;
        Path fam=root.resolve("cohort"+suffix+".fam"),bim=root.resolve("cohort"+suffix+".bim"),bed=root.resolve("cohort"+suffix+".bed"),pheno=root.resolve("phenotypes"+suffix+".txt"),model=root.resolve("model"+suffix+".txt");
        Files.writeString(fam,"F0 I0 0 0 1 -9\nF1 I1 0 0 2 -9\nF2 I2 0 0 1 -9\nF3 I3 0 0 2 -9\nF4 I4 0 0 1 -9\nF5 I5 0 0 2 -9\n");
        Files.writeString(bim,"1 s0 0.001 100000 A G\n1 s1 0.002 200000 A G\n2 s2 0.001 100000 A G\n2 s3 0.002 200000 A G\n");
        int[][] genotypes={{2,1,0,0,0,0},{9,1,2,0,1,2},{9,2,1,0,2,1},{9,2,1,0,2,1}};
        var bytes=new ByteArrayOutputStream();bytes.writeBytes(new byte[]{0x6c,0x1b,1});
        for(int[] row:genotypes){byte[] packed=new byte[2];for(int n=0;n<row.length;n++){int bits=switch(row[n]){case 0->3;case 1->2;case 2->0;default->1;};packed[n>>2]|=(byte)(bits<<((n&3)*2));}bytes.writeBytes(packed);}Files.write(bed,bytes.toByteArray());
        Files.writeString(pheno,"FID IID Y\nF0 I0 1\nF1 I1 2\nF2 I2 3\nF3 I3 4\nF4 I4 5\nF5 I5 6\n");Files.writeString(model,"s0\ns1\n");
        var job=new LinkedHashMap<String,Object>();job.put("id","trait");job.put("mode","lmmInfOnly");job.put("genotype",Map.of("fam",fam.toString(),"chromosomes",List.of(Map.of("bim",bim.toString(),"bed",bed.toString()))));
        job.put("phenotype",Map.of("file",pheno.toString(),"column","Y"));var cov=new LinkedHashMap<String,Object>();cov.put("file",null);cov.put("categorical",List.of());cov.put("quantitative",List.of());cov.put("missing_indicators",false);job.put("covariates",cov);
        job.put("exclusions",Map.of("participants",List.of(),"variants",List.of(),"model_snps",List.of(model.toString())));var cal=new LinkedHashMap<String,Object>();cal.put("kind","none");cal.put("file",null);cal.put("column","LDSCORE");cal.put("match_bp",false);job.put("calibration",cal);job.put("genetic_map",null);
        var dosage=new LinkedHashMap<String,Object>();dosage.put("sample_ids",null);dosage.put("files",List.of());job.put("dosages",dosage);var impute=new LinkedHashMap<>(dosage);impute.put("minimum_maf",0);job.put("impute2",impute);
        job.put("bgen",Map.of("files",List.of(),"minimum_maf",0,"minimum_info",0));job.put("num_threads",1);job.put("options",Map.of("maxMissingPerSnp",0.5,"maxMissingPerIndiv",0.6));
        var capacities=new LinkedHashMap<String,Object>();for(String name:List.of("maximum_input_bytes","maximum_decoded_bytes","maximum_output_bytes","maximum_member_bytes"))capacities.put(name,100_000_000);
        capacities.put("maximum_input_rows",100000);capacities.put("maximum_samples",100000);capacities.put("maximum_variants",100000);capacities.put("maximum_jobs",100);capacities.put("maximum_line_bytes",100000);capacities.put("maximum_output_rows",100000);capacities.put("maximum_files",10000);capacities.put("timeout_seconds",60);
        return BoltLmmWorkflowData.request(new LinkedHashMap<>(Map.of("schema_version",1,"operation",BoltLmmWorkflowData.OPERATION,"edition",edition,"runtime",root.resolve("binding.json").toString(),"jobs",List.of(job),"diagnostic_policy","retain-source-warnings","capacities",capacities)),null);
    }
    private static void le16(OutputStream out,int value) throws IOException {out.write(value&255);out.write((value>>>8)&255);}
    private static void le32(OutputStream out,int value) throws IOException {le16(out,value);le16(out,value>>>16);}
    private static void string(OutputStream out,String value,boolean large) throws IOException {byte[] bytes=value.getBytes(StandardCharsets.US_ASCII);if(large)le32(out,bytes.length);else le16(out,bytes.length);out.write(bytes);}
    private static byte[] bgen() throws IOException {
        var data=new ByteArrayOutputStream();le32(data,6);le16(data,2);data.write(2);data.write(2);for(int n=0;n<6;n++)data.write(n==0?130:2);data.write(0);data.write(8);
        for(int g:new int[]{2,0,1,1,2,0}){data.write(g==2?255:0);data.write(g==1?255:0);}byte[] raw=data.toByteArray();var compressed=new ByteArrayOutputStream();try(var out=new DeflaterOutputStream(compressed)){out.write(raw);}
        var file=new ByteArrayOutputStream();le32(file,20);le32(file,20);le32(file,1);le32(file,6);file.writeBytes(new byte[]{'b','g','e','n'});le32(file,9);
        string(file,"internal",false);string(file,"bg",false);string(file,"1",false);le32(file,123456);le16(file,2);string(file,"A",true);string(file,"G",true);le32(file,compressed.size()+4);le32(file,raw.length);file.writeBytes(compressed.toByteArray());return file.toByteArray();
    }
}
