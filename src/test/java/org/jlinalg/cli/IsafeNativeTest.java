/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IsafeNativeTest {
    @TempDir Path temp;
    private static final String VCF = "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    private static String variant(int p, String alt, String genotypes) {
        return "1\t"+p+"\t.\tA\t"+alt+"\t.\tPASS\t.\tGT\t"+genotypes+"\n";
    }
    private int score(String name,String... args) {
        var cmd = new ArrayList<>(List.of("score","--out",temp.resolve(name).toString()));
        cmd.addAll(List.of(args));
        return IsafeCli.run(cmd.toArray(String[]::new),System.out,System.err);
    }
    @Test void polarizedVcfAgreesWithHapAcrossFixedAndMultiallelicRecords() throws Exception {
        Path v = Files.writeString(temp.resolve("selected.vcf"),VCF
                +variant(2,"G","0|1\t1\t0|0")+variant(3,"C","0|1\t0\t0|0")
                +variant(4,"T","1|0\t1\t0|0")+variant(5,"G,T","0|1\t2\t0|2")+variant(6,"T","1|1\t1\t0|0"));
        Path h = Files.writeString(temp.resolve("alleles.hap"),"2\t0\t1\t1\n3\t1\t0\t1\n4\t1\t0\t1\n6\t1\t1\t1\n");
        Path fasta = Files.writeString(temp.resolve("ancestor.fa"),">arbitrary_description\nAACAAA\n");
        Path samples = Files.writeString(temp.resolve("sample.tsv"),"EUR\tA\nEUR\tB\n");
        assertEquals(0,score("vcf","--vcf",v.toString(),"--chrom","1","--center","20","--case-samples",samples.toString(),
                "--ancestral-fasta",fasta.toString(),"--mode","safe","--lead-pos","3"));
        assertEquals(0,score("hap","--hap",h.toString(),"--mode","safe","--lead-pos","3"));
        assertArrayEquals(Files.readAllBytes(temp.resolve("hap/scores.tsv")),Files.readAllBytes(temp.resolve("vcf/scores.tsv")));
        assertArrayEquals(Files.readAllBytes(temp.resolve("hap/lead-ld.tsv")),Files.readAllBytes(temp.resolve("vcf/lead-ld.tsv")));
        assertEquals(4,Files.readAllLines(temp.resolve("vcf/lead-ld.tsv")).size());
        assertTrue(Files.readString(temp.resolve("vcf/WARNINGS.md")).contains("No candidate score"));
    }
    @Test void rejectsUnphasedMalformedAndMissingInputsWithStatus() throws Exception {
        Path v = Files.writeString(temp.resolve("bad.vcf"),VCF+variant(2,"G","0/0\t1\t0|1"));
        assertEquals(2,score("phase","--vcf",v.toString(),"--region","1:1-50","--mode","safe"));
        assertFalse(Files.exists(temp.resolve("phase/scores.tsv")));
        assertTrue(Files.readString(temp.resolve("phase/WARNINGS.md")).contains("phased GT"));
        assertEquals(3,score("missing","--hap",temp.resolve("no-file").toString()));
        Path h = Files.writeString(temp.resolve("bad.hap"),"2\t1\t0\n3\t1\t2\n");
        assertEquals(2,score("binary","--hap",h.toString()));
    }
    @Test void checksGapsBeforeDroppingFixedSitesAndRequiresExplicitSafeMode() throws Exception {
        Path h = Files.writeString(temp.resolve("data.hap"),"1\t0\t0\t0\n20001\t1\t0\t0\n20002\t1\t1\t0\n");
        assertEquals(2,score("gap","--hap",h.toString(),"--mode","safe"));
        assertEquals(2,score("small","--hap",h.toString(),"--ignore-gaps","true"));
        assertEquals(0,score("ok","--hap",h.toString(),"--mode","safe","--ignore-gaps","true"));
        assertEquals(3,Files.readAllLines(temp.resolve("ok/scores.tsv")).size());
    }
    @Test void regionAndSamplingFollowReferenceBoundaries() {
        var r = IsafeInputs.region(Map.of("center","500001","chrom","2"));
        assertEquals(100001,r.start()); assertEquals(900001,r.end());
        assertTrue(r.contains(900001)); assertFalse(r.contains(100000));
        assertEquals(1,IsafeInputs.region(Map.of("chrom","2","center","11")).start());
        assertEquals(7,IsafeInputs.region(Map.of("region","chr1:7-9")).start());
        // numpy.random.RandomState(0).choice(5, 6) -> 4, 0, 3, 3, 3, 1.
        assertEquals(List.of(0,1,3,4),IsafeVcf.sampleControls(5,6,0).stream().boxed().toList());
    }
    @Test void sharedVcfEnforcesDisjointGroupsAndAddsForcedControlOnce() throws Exception {
        Path v = Files.writeString(temp.resolve("all.vcf"),VCF+variant(2,"G","0|1\t1\t0|0")
                +variant(3,"C","1|0\t0\t1|1")+variant(4,"T","0|0\t1\t0|1"));
        Path c = Files.writeString(temp.resolve("cases"),"X\tA\nX\tB\n");
        Path other = Files.writeString(temp.resolve("controls"),"Y\tC\n");
        var m = new HashMap<String,Object>();
        var opts = new HashMap<>(Map.of("vcf",v.toString(),"control-vcf",v.toString(),"case-samples",c.toString(),
                "control-samples",other.toString(),"force-random","true","control-rate","0.25","seed","0"));
        var data = IsafeVcf.load(opts,new IsafeInputs.Region("1",1,5),m,new ArrayList<>());
        assertArrayEquals(new byte[]{0,1,1,0},data.get(0).alleles());
        assertEquals(1,m.get("distinct_control_haplotypes"));
        opts.put("control-samples",c.toString());
        assertThrows(java.io.IOException.class,()->IsafeVcf.load(opts,new IsafeInputs.Region("1",1,5),m,new ArrayList<>()));
    }
    @Test void sampleFileOrderControlsHaplotypeOrderAndSeededSelection() throws Exception {
        Path v=Files.writeString(temp.resolve("ordered.vcf"),VCF+variant(20,"G","0|1\t0\t1"));
        Path cases=Files.writeString(temp.resolve("cases.tsv"),"EUR\tC\nEUR\tA\n");
        var region=new IsafeInputs.Region("1",19,22);
        var meta=new HashMap<String,Object>();
        var ordered=IsafeVcf.load(Map.of("vcf",v.toString(),"case-samples",cases.toString()),region,meta,new ArrayList<>());
        assertArrayEquals(new byte[]{1,0,1},ordered.get(0).alleles());
        Files.writeString(cases,"EUR\tA\n");
        Path controls=Files.writeString(temp.resolve("controls.tsv"),"X\tC\nX\tB\n");
        var opts=Map.of("vcf",v.toString(),"control-vcf",v.toString(),"case-samples",cases.toString(),
                "control-samples",controls.toString(),"force-random","true","control-rate","0.3333333333333333","seed","0");
        var mixed=IsafeVcf.load(opts,region,meta,new ArrayList<>());
        assertEquals(1,meta.get("control_draws"));
        assertArrayEquals(new byte[]{0,1,1},mixed.get(0).alleles());
    }

    @Test void vcfRegionUsesRecordOverlapAndLiteralSingleBasePolarization() throws Exception {
        Path v=Files.writeString(temp.resolve("overlap.vcf"),VCF
                +"1\t15\t.\tAAAAAAA\tA\t.\tPASS\t.\tGT\t0|1\t0\t1\n"
                +variant(20,"N","0|1\t0\t0")+variant(24,"T","1|0\t0\t1"));
        Path fasta=Files.writeString(temp.resolve("ancestor.fa"),">1\n"+"A".repeat(19)+"NAAAAT\n");
        var actual=IsafeVcf.load(Map.of("vcf",v.toString(),"ancestral-fasta",fasta.toString()),
                new IsafeInputs.Region("1",20,22),new HashMap<>(),new ArrayList<>());
        assertEquals(List.of(15,20),actual.stream().map(IsafeInputs.Site::position).toList());
        assertArrayEquals(new byte[]{0,1,0,1},actual.get(0).alleles());
        assertArrayEquals(new byte[]{1,0,1,1},actual.get(1).alleles());
        Path hap=Files.writeString(temp.resolve("pos.hap"),"15\t0\t1\n20\t1\t0\n24\t1\t0\n");
        assertEquals(List.of(20),IsafeInputs.hap(hap,new IsafeInputs.Region("1",20,22)).stream().map(IsafeInputs.Site::position).toList());
    }

    @Test void zeroRoundedControlDrawsAreValidWhenOnlyFrequenciesTriggerSampling() throws Exception {
        var names=new ArrayList<String>();var calls=new ArrayList<String>();var groups=new ArrayList<String>();
        for(int i=0;i<12;i++){
            names.add("S"+i);calls.add(i==0?"0":"1");groups.add((i==0?"minor":"major")+"\tS"+i);
        }
        Path v=Files.writeString(temp.resolve("cases.vcf"),VCF.replace("A\tB\tC\n",String.join("\t",names)+"\n")
                +variant(30,"G",String.join("\t",calls)));
        Path labels=Files.write(temp.resolve("sample.tsv"),groups);
        var opts=new HashMap<>(Map.of("vcf",v.toString(),"case-samples",labels.toString(),"control-rate","0"));
        var meta=new HashMap<String,Object>();
        var result=IsafeVcf.load(opts,new IsafeInputs.Region("1",1,40),meta,new ArrayList<>());
        assertEquals(true,meta.get("mddaf_triggered")); assertEquals(0,meta.get("control_draws"));
        assertEquals(12,result.get(0).alleles().length);
        opts.put("force-random","true");
        assertThrows(java.io.IOException.class,()->IsafeVcf.load(opts,new IsafeInputs.Region("1",1,40),meta,new ArrayList<>()));
    }

    @Test void wholeRegionSafeIgnoresPsiAndIntegratedCutoffUsesLiteralComparison() throws Exception {
        Path hap=Files.writeString(temp.resolve("scores.hap"),"1\t0\t1\n2\t0\t1\n3\t0\t1\n4\t0\t1\n");
        assertEquals(0,score("safe-psi","--hap",hap.toString(),"--mode","safe","--output-psi","true"));
        assertFalse(Files.exists(temp.resolve("safe-psi/psi.tsv")));
        assertEquals(5,Files.readAllLines(temp.resolve("safe-psi/scores.tsv")).size());
        for(String cutoff:List.of("2","-1","NaN")) {
            String path="integrated-"+cutoff;
            assertEquals(0,score(path,"--hap",hap.toString(),"--mode","isafe","--window","2","--step","1",
                    "--min-sites","2","--min-span","0","--max-freq",cutoff));
            int rows=Files.readAllLines(temp.resolve(path+"/scores.tsv")).size();
            if(cutoff.equals("2")) assertTrue(rows>1);else assertEquals(1,rows);
        }
    }

    @Test void distinctVcfFilesMatchExactRefAltAndRejectDuplicateKeys() throws Exception {
        Path v = Files.writeString(temp.resolve("cases.vcf"),VCF+variant(2,"G","1|1\t1\t1|1")
                +variant(3,"T","1|0\t0\t0|0")+variant(5,"T","0|0\t1\t0|0"));
        String ctlHeader = VCF.replace("\tA\tB\tC\n","\tD\tE\tF\n");
        Path c = Files.writeString(temp.resolve("controls.vcf"),ctlHeader+variant(2,"G","0|0\t0\t0|0")
                +variant(3,"C","0|0\t0\t0|0")+variant(5,"T","0|0\t1\t0|0"));
        var opts = Map.of("vcf",v.toString(),"control-vcf",c.toString());
        var m = new HashMap<String,Object>();
        var data = IsafeVcf.load(opts,new IsafeInputs.Region("1",1,5),m,new ArrayList<>());
        assertEquals(List.of(2,5),data.stream().map(IsafeInputs.Site::position).toList());
        assertEquals(true,m.get("mddaf_triggered")); assertEquals(1,m.get("control_draws"));
        Files.writeString(c,variant(5,"T","0|0\t1\t0|0"),java.nio.file.StandardOpenOption.APPEND);
        assertThrows(java.io.IOException.class,()->IsafeVcf.load(opts,new IsafeInputs.Region("1",1,5),m,new ArrayList<>()));
    }
}
