/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import htsjdk.tribble.index.IndexFactory;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.variant.vcf.VCFCodec;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GwasHarmoniserNativeTest {
    @TempDir Path dir;
    static final String HEADER = "chromosome\tbase_pair_location\teffect_allele\tother_allele";
    static final String VCF_HEADER = "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
            + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"ALT frequency\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    static String variant(int pos,String id,String ref,String alts,String info) {
        return String.join("\t","1",Integer.toString(pos),id,ref,alts,".","PASS",info)+"\n";
    }
    static String input(int pos,String ea,String oa,String... extra) {
        return "1\t"+pos+"\t"+ea+"\t"+oa+(extra.length==0 ? "" : "\t"+String.join("\t",extra))+"\n";
    }
    Path write(String name,String text) throws Exception { return Files.writeString(dir.resolve(name),text); }
    Path panel() throws Exception {
        return write("panel.vcf",VCF_HEADER+variant(1,"rsA","A","C","AF=0.2")+variant(2,"rsP","A","T","AF=0.25"));
    }
    int run(String op,String root,Path data,Path panel,String... extras) {
        var args=new ArrayList<>(List.of(op,"--sumstats",data.toString(),"--reference",panel.toString(),"--out",dir.resolve(root).toString()));
        args.addAll(List.of(extras));
        return GwasHarmoniserCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    List<Map<String,String>> records(String name) throws Exception {
        List<Map<String,String>> rows=new ArrayList<>();
        var format=org.apache.commons.csv.CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var reader=Files.newBufferedReader(dir.resolve(name)); var table=format.parse(reader)) {
            for (var row:table) rows.add(row.toMap());
        }
        return rows;
    }
    static List<String> values(List<Map<String,String>> rows,String key) {
        return rows.stream().map(r->r.get(key)).toList();
    }
    Map<String,String> counts(String root) throws Exception {
        Map<String,String> result=new HashMap<>();
        for (var row:records(root+"/counts.tsv")) result.put(row.get("metric"),row.get("value"));
        return result;
    }

    @Test void fourOrientationsPreserveEffectEstimatesAndSourceIdentity() throws Exception {
        String[] cols={"variant_id","beta","z_score","odds_ratio","ci_lower","ci_upper","effect_allele_frequency","neg_log_10_p_value","standard_error","cohort"};
        var body=new StringBuilder(HEADER+"\t"+String.join("\t",cols)+"\n");
        String[][] pairs={{"C","A"},{"A","C"},{"G","T"},{"T","G"},{"T","A"}};
        for (int i=0;i<pairs.length;i++) body.append(input(i==4 ? 2 : 1,pairs[i][0],pairs[i][1],"id"+i,"2","4","2","2","8","0.25","2","0.2","studyA"));
        assertEquals(0,run("harmonise","out",write("in.tsv",body.toString()),panel()));
        List<Map<String,String>> decisions=records("out/decisions.tsv"), out=records("out/harmonised.tsv");
        assertEquals(List.of("10","11","12","13","9"),values(decisions,"hm_code"));
        assertEquals(List.of("false","true","false","true","false"),values(decisions,"swapped"));
        assertEquals(List.of("2.0","-2.0","2.0","-2.0","#NA"),values(out,"beta"));
        assertEquals(List.of("4.0","-4.0","4.0","-4.0","#NA"),values(out,"z_score"));
        assertEquals(List.of("2.0","0.5","2.0","0.5","#NA"),values(out,"odds_ratio"));
        assertEquals(List.of("0.25","0.75","0.25","0.75","#NA"),values(out,"effect_allele_frequency"));
        assertEquals("0.125",out.get(1).get("ci_lower")); assertEquals("0.5",out.get(1).get("ci_upper"));
        assertEquals("1_1_A_C",decisions.get(0).get("reference_variant_id"));
        assertEquals("T",decisions.get(4).get("effect_allele"));
        assertEquals(List.of("C","C","C","C","#NA"),values(out,"effect_allele"));
        assertEquals("id4",out.get(4).get("variant_id")); assertEquals("#NA",out.get(4).get("rsid"));
        assertEquals("0.01",out.get(4).get("p_value")); assertEquals("0.2",out.get(4).get("standard_error"));
        assertEquals("studyA",out.get(4).get("cohort"));
        assertEquals("drop",counts("out").get("applied_palin_mode"));
    }
    @Test void explicitPalindromeModesRecordOverrideAndSwap() throws Exception {
        var data=write("data",HEADER+"\n"+input(2,"T","A")+input(2,"A","T"));
        var panel=panel();
        for (String mode:List.of("forward","reverse","drop")) {
            assertEquals(0,run("consensus",mode,data,panel,"--palin-mode",mode));
            var r=records(mode+"/decisions.tsv");
            var expected=switch(mode){case "forward"->List.of("5","6"); case "reverse"->List.of("8","7"); default->List.of("9","9");};
            assertEquals(expected,values(r,"hm_code"));
            assertEquals("#NA",counts(mode).get("Full_ratio")); assertEquals("drop",counts(mode).get("palin_mode"));
            assertEquals(mode,counts(mode).get("applied_palin_mode"));
            assertFalse(Files.exists(dir.resolve(mode+"/harmonised.tsv")));
        }
    }
    @Test void cohortConsensusUsesOnlyInformativeRowsAtInclusiveThreshold() throws Exception {
        String data=HEADER+"\n"+input(1,"C","A").repeat(99)+input(1,"T","G")+input(2,"A","T").repeat(7);
        var sum=write("sum",data); var ref=panel();
        for (String method:List.of("full","two-stage")) {
            assertEquals(0,run("consensus",method,sum,ref,"--consensus-method",method));
            var counts=counts(method);
            assertEquals("0.99",counts.get("Full_ratio")); assertEquals("forward",counts.get("palin_mode"));
            assertEquals("7",counts.get("Palindromic variant"));
            if (method.equals("two-stage")) assertEquals("rerun",counts.get("screen_decision"));
        }
        var rev=write("reverse.tsv",HEADER+"\n"+input(1,"C","A")+input(1,"G","T").repeat(99));
        assertEquals(0,run("consensus","reverse",rev,ref));
        assertEquals("reverse",counts("reverse").get("palin_mode"));
    }
    @Test void frequencyInferenceHonorsAltFrequencyAndBothMafLimits() throws Exception {
        String f=HEADER+"\teffect_allele_frequency\n";
        String[][] rows={{"T","A",".25"},{"A","T",".25"},{"A","T",".75"},{"T","A",".75"},{"T","A",".5"},{"T","A","0"},{"T","A","NA"}};
        for (var r:rows) f+=input(2,r[0],r[1],r[2]);
        var data=write("in",f); var panel=panel();
        assertEquals(0,run("harmonise","infer",data,panel,"--palin-mode","infer","--af-field","AF"));
        assertEquals(List.of("1","2","3","4","18","17","17"),values(records("infer/decisions.tsv"),"hm_code"));
        assertEquals(0,run("harmonise","missing",data,panel,"--palin-mode","infer"));
        assertEquals("17",records("missing/decisions.tsv").get(0).get("hm_code"));
        assertEquals("1_2_A_T",records("infer/harmonised.tsv").get(0).get("variant_id"));
    }
    @Test void upstreamZeroAndPartialIntervalSemanticsAreFlagged() throws Exception {
        var data=write("in",HEADER+"\teffect_allele_frequency\tbeta\tci_lower\tci_upper\n"+input(1,"A","C","0","0","2","."));
        assertEquals(0,run("harmonise","zero",data,panel()));
        var row=records("zero/harmonised.tsv").get(0);
        assertEquals(0,Double.parseDouble(row.get("effect_allele_frequency")));
        assertEquals(-Double.MIN_NORMAL,Double.parseDouble(row.get("beta")));
        assertEquals("2.0",row.get("ci_lower")); assertEquals("#NA",row.get("ci_upper"));
        var warnings=Files.readString(dir.resolve("zero/WARNINGS.md"));
        assertTrue(warnings.contains("zero effect-allele frequency")); assertTrue(warnings.contains("Only one odds-ratio confidence bound"));
    }
    @Test void ambiguousMultiallelicAndOverlappingDeletionMatches() throws Exception {
        var ref=write("p.vcf",VCF_HEADER+variant(1,"r1","A","C,G",".")+variant(5,"r2","AT","AA,TT",".")
                +variant(10,"x","A","C",".")+variant(10,"y","A","C",".")+variant(15,"z","A","C",".")
                +variant(15,"z","A","C",".")+variant(30,"deletion","AC","A","."));
        var data=write("in",HEADER+"\trsid\n"+input(1,"G","A",".")+input(5,"AT","AA",".")+input(10,"C","A",".")
                +input(10,"C","A","y")+input(15,"C","A","z")+input(31,"A","AC",".")+input(3,"N","G","."));
        assertEquals(0,run("harmonise","match",data,ref));
        var r=records("match/decisions.tsv");
        assertEquals(List.of("10","16","15","10","16","10","14"),values(r,"hm_code"));
        assertEquals("1_1_A_G",r.get(0).get("reference_variant_id")); assertEquals("y",r.get(3).get("reference_rsid"));
        assertEquals("30",records("match/harmonised.tsv").get(5).get("base_pair_location"));
        assertEquals("4",counts("match").get("No VCF record found"));
        assertEquals("1",counts("match").get("Invalid variant for harmonisation"));
    }
    @Test void tabixAndPlainVcfAgreeForAnOverlappingDeletion() throws Exception {
        var plain=write("d.vcf",VCF_HEADER+variant(10,"del","AC","A","AF=0.25"));
        Path bg=dir.resolve("d.vcf.gz");
        try (var out=new BlockCompressedOutputStream(bg.toFile())) { Files.copy(plain,out); }
        IndexFactory.createTabixIndex(bg,new VCFCodec(),TabixFormat.VCF,null).writeBasedOnFeaturePath(bg);
        var data=write("in",HEADER+"\n"+input(11,"A","AC")+input(13,"A","AC"));
        for (var vcf:List.of(plain,bg)) assertEquals(0,run("harmonise",vcf.getFileName()+".out",data,vcf));
        assertEquals(Files.readString(dir.resolve("d.vcf.out/decisions.tsv")),Files.readString(dir.resolve("d.vcf.gz.out/decisions.tsv")));
        assertEquals(List.of("10","15"),values(records("d.vcf.gz.out/decisions.tsv"),"hm_code"));
    }
    @Test void invalidOrMissingInputsPublishOnlyAnActionableStatus() throws Exception {
        var ref=panel(); var missing=dir.resolve("absent");
        assertEquals(3,run("consensus","skip",missing,ref));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        var malformed=write("input",HEADER+"\teffect_allele_frequency\n"+input(1,"C","A","1.2"));
        assertEquals(2,run("harmonise","fail",malformed,ref));
        assertTrue(Files.readString(dir.resolve("fail/WARNINGS.md")).contains("outside [0,1]"));
        assertFalse(Files.exists(dir.resolve("fail/decisions.tsv"))); assertFalse(Files.exists(dir.resolve("fail/harmonised.tsv")));
    }
}
