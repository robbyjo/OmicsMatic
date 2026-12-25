/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class QtlEnrichmentTest {
    @TempDir Path temp;
    private static final String SUSIE = "cluster_id\tqtl_type\tphenotype_id\tvariant_id\tcs_id\tpip\n";
    private static final String PAIRS = "phenotype_1_id\tcs_idx1\tphenotype_2_id\tcs_idx2\tPP.H4\n";
    private static final String ANNOTATIONS =
            "tissue\tphenotype_id\tcs_id\tvariant_id\tegene_id\tvep_info\tqtl_in_tad\tlog2_aFC\n";
    private static final String G1 = "ENSG1.1", G2 = "ENSG2.1", CLUSTER = G1+"_"+G2;
    private static final String E = CLUSTER+"_e_"+G1, PC = CLUSTER+"_pc1", PC2 = CLUSTER+"_pc2";
    private static final String INFO = "CSQ=A|splice_region_variant|ENSG1,A|promoter|";
    private static final String STOP = "CSQ=A|stop_gained|ENSG2";

    private static String variant(String phenotype, String variant, String pip) {
        String type = phenotype.contains("_e_") ? "eqtl" : "pcqtl";
        return CLUSTER+"\t"+type+"\t"+phenotype+"\t"+variant+"\t1\t"+pip+"\n";
    }
    private static String pair(String a, String b, String probability) {
        return a+"\t1\t"+b+"\t1\t"+probability+"\n";
    }
    private static String annotations(String phenotype, String variant, String info, int tad, String x, String y) {
        String prefix = "Blood\t"+phenotype+"\t1\t"+variant+"\t";
        String suffix = "\t"+info+"\t"+tad+"\t";
        return prefix+G1+suffix+x+"\n"+prefix+G2+suffix+y+"\n";
    }
    private Path file(String data) throws IOException {
        Path f = temp.resolve(UUID.randomUUID()+".tsv");
        return data==null ? f : Files.writeString(f,data);
    }
    private Path run(int code, String mode, String sets, String pairs, String annotations) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("qtl-enrichment","--mode",mode,"--susie",file(sets).toString(),
                "--pairs",file(pairs).toString(),"--tissue","Blood","--out",out.toString()));
        if (mode.equals("fit")) args.addAll(List.of("--annotations",file(annotations).toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,VepToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (code!=0) {
            String warning = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warning.contains(code==3 ? "SKIP3" : "FAIL2"),warning);
            for (String table : List.of("credible-sets","gene-effects","observations","enrichment"))
                assertFalse(Files.exists(out.resolve(table+".tsv")),table);
        }
        return out;
    }

    private static Map<String,Map<String,String>> table(Path out, String name, String key) throws IOException {
        var rows = new HashMap<String,Map<String,String>>();
        try (var data = PhmTables.open(out.resolve(name+".tsv"),"tissue",key)) {
            for (var row : data) {
                assertTrue(row.isConsistent());
                assertEquals("Blood",row.get("tissue"));
                assertNull(rows.put(row.get(key),row.toMap()),row.get(key));
            }
        }
        return rows;
    }
    private static void close(double expected, Map<String,String> row, String key) {
        assertNotNull(row);
        assertEquals(expected,Double.parseDouble(row.get(key)),1e-9,key);
    }

    @Test void globalFlagsAndMissingPanel() {
        var text = new ByteArrayOutputStream();
        var sink = new PrintStream(text);
        var out = temp.resolve("missing-panel");
        assertEquals(3,VepToolsCli.run(new String[]{"qtl-enrichment","--mode","fit","--out",out.toString(),
                "--no-config","--no-log"},sink,sink));
        assertTrue(text.toString().contains("--annotations"));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void strictEdgeThresholdLeavesSingletonsAndPreservesEachSetsMass() throws IOException {
        String sets = SUSIE+variant(E,"rs1","0.2")+variant(E,"rs2","0.6")
                +variant(PC,"rs2","0.4")+variant(PC2,"rs3","1");
        String pairs = PAIRS+pair(E,PC,"0.75001")+pair(PC,PC2,"0.75");
        Path out = run(0,"audit",sets,pairs,null);
        var rows = table(out,"credible-sets","cs_phenotype_id");
        assertEquals(Set.of(E+"_cs_1",PC+"_cs_1",PC2+"_cs_1"),rows.keySet());
        var e = rows.get(E+"_cs_1");
        var pc = rows.get(PC+"_cs_1");
        assertEquals(CLUSTER,e.get("cluster_id"));
        assertEquals(e.get("signal_id"),pc.get("signal_id"));
        assertNotEquals(pc.get("signal_id"),rows.get(PC2+"_cs_1").get("signal_id"));
        assertEquals("2",e.get("variants"));
        assertEquals("1",pc.get("variants"));
        close(.8,e,"pip_sum");
        close(.4,pc,"pip_sum");
        for (String table : List.of("gene-effects","observations","enrichment"))
            assertFalse(Files.exists(out.resolve(table+".tsv")));
    }

    @Test void cancellationPrecedesMagnitudeAndMissingEffectDoesNotShrinkDenominator() throws IOException {
        String sets = SUSIE+variant(E,"rs1","0.2")+variant(E,"rs2","0.6");
        // Reverse variant order to catch accidental positional pairing.
        String panel = ANNOTATIONS+annotations(E,"rs2",STOP,0,"-3","2")
                +annotations(E,"rs1",INFO,1,"3","NA");
        Path out = run(0,"fit",sets,PAIRS,panel);
        var genes = table(out,"gene-effects","egene_id");
        assertEquals(Set.of(G1,G2),genes.keySet());
        var first = genes.get(G1);
        var second = genes.get(G2);
        close(.8,first,"pip_sum");
        close(.8,second,"pip_sum");
        close(-1.5,first,"signed_afc");
        close(1.5,first,"abs_afc");
        close(1.5,second,"signed_afc");
        close(1.5,second,"abs_afc");
        var obs = table(out,"observations","cs_phenotype_id").get(E+"_cs_1");
        close(0,obs,"cv_afc");
        assertEquals("0",obs.get("high"));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.toLowerCase(Locale.ROOT).contains("missing") || warning.contains("NA"),warning);
    }

    @Test void consequenceMatchingUsesUnversionedGenesAndPreservesTheStopCall() throws IOException {
        String info = INFO+",A|stop_gained|ENSG2";
        Path out = run(0,"fit",SUSIE+variant(PC,"rs4","1"),PAIRS,
                ANNOTATIONS+annotations(PC,"rs4",info,1,"2","4"));
        var genes = table(out,"gene-effects","egene_id");
        close(1,genes.get(G1),"splice");
        close(0,genes.get(G1),"nmd");
        close(0,genes.get(G2),"splice");
        close(1,genes.get(G2),"nmd");
        var obs = table(out,"observations","cs_phenotype_id").get(PC+"_cs_1");
        close(2,obs,"num_genes");
        close(1,obs,"tad");
        close(1,obs,"vep_promoter");
        close(1,obs,"vep_multi_gene");
        close(0,obs,"vep_single_gene");
    }

    @Test void sampleCvAndStrictMedianSplitWithSmallGroups() throws IOException {
        String sets = SUSIE+variant(E,"rs1","1")+variant(PC,"rs2","1")+variant(PC2,"rs3","1");
        String panel = ANNOTATIONS+annotations(E,"rs1",INFO,1,"2","2")
                +annotations(PC,"rs2",INFO,1,"-1","3")+annotations(PC2,"rs3",STOP,0,"0","2");
        Path out = run(0,"fit",sets,PAIRS,panel);
        var rows = table(out,"observations","cs_phenotype_id");
        double middle = 50*Math.sqrt(2);
        close(0,rows.get(E+"_cs_1"),"cv_afc");
        close(middle,rows.get(PC+"_cs_1"),"cv_afc");
        close(2*middle,rows.get(PC2+"_cs_1"),"cv_afc");
        for (String name : List.of(E,PC,PC2)) {
            var r = rows.get(name+"_cs_1");
            close(middle,r,"median_cv");
            assertEquals(name.equals(PC2) ? "1" : "0",r.get("high"));
        }
        assertTrue(Files.readString(out.resolve("enrichment.tsv")).contains("small_groups_clusters_1_null_2"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void linkedSetsPoolFiniteCvsWithoutFillingAnUndefinedSingleton() throws IOException {
        String sets = SUSIE+variant(E,"rs1","1")+variant(PC,"rs2","1")+variant(PC2,"rs3","1");
        String panel = ANNOTATIONS+annotations(E,"rs1",INFO,1,"1","1")
                +annotations(PC,"rs2",INFO,1,"0","-2")+annotations(PC2,"rs3",STOP,0,"0","0");
        Path out = run(0,"fit",sets,PAIRS+pair(E,PC,".99"),panel);
        var rows = table(out,"observations","cs_phenotype_id");
        for (String name : List.of(E,PC))
            close(50*Math.sqrt(2),rows.get(name+"_cs_1"),"signal_cv");
        var empty = rows.get(PC2+"_cs_1");
        assertEquals("NA",empty.get("cv_afc"));
        assertEquals("NA",empty.get("signal_cv"));
        assertEquals("NA",empty.get("high"));
    }

    @Test void missingDuplicateAndConflictingAnnotationsRejectTheWholePanel() throws IOException {
        String sets = SUSIE+variant(PC,"rs1","1");
        String rows = annotations(PC,"rs1",INFO,1,"-1","3");
        String first = rows.lines().findFirst().orElseThrow()+"\n";
        for (String bad : List.of(first,rows+first,rows.replaceFirst("splice_region_variant","other"),
                rows.replaceFirst("\t1\t-1\n","\t0\t-1\n"),rows.replace("\t3\n","\tInfinity\n"),
                rows.replace("\t3\n","\tbad\n"),rows.replace("Blood","Other")))
            run(2,"fit",sets,PAIRS,ANNOTATIONS+bad);
    }

    @Test void malformedSetsAndPosteriorFailBeforeAdmission() throws IOException {
        for (String bad : List.of("NaN","-0.1","1.2")) {
            run(2,"audit",SUSIE+variant(E,"rs1",bad),PAIRS,null);
            run(2,"audit",SUSIE+variant(E,"rs1","1")+variant(PC,"rs2","1"),PAIRS+pair(E,PC,bad),null);
        }
        for (String malformed : List.of(G1,G1+"_"+G1))
            run(2,"audit",SUSIE+variant(E,"rs1","1").replace(CLUSTER,malformed),PAIRS,null);
    }

    @Test void massAboveOneIsReportedAndInvalidMembershipIsRejected() throws IOException {
        String one = variant(E,"rs1","0.7");
        Path out = run(0,"audit",SUSIE+one+variant(E,"rs2","0.8"),PAIRS,null);
        close(1.5,table(out,"credible-sets","cs_phenotype_id").get(E+"_cs_1"),"pip_sum");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("PIP mass above one"));
        run(2,"audit",SUSIE+one+one,PAIRS,null);
        run(2,"audit",SUSIE+variant(E,"rs1","0"),PAIRS,null);
        run(2,"audit",SUSIE+one,PAIRS+pair(E,PC,"0.9"),null);
    }

    @Test void unavailableFilesAreSkipped() throws IOException {
        String sets = SUSIE+variant(PC,"rs2","1");
        run(3,"audit",null,PAIRS,null);
        run(3,"audit",sets,null,null);
        run(3,"fit",sets,PAIRS,null);
    }
}
