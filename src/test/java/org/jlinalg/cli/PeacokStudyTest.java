/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PeacokStudyTest {
    @TempDir Path temp;
    private static final String META="phenotype\ttype\tfield_id\tcoding_value\ticd10_chapter\tplain_english_name\tcases_count\tcontrols_count\tgrp\tctgy\n";
    private static final String BURDEN="Gene\tModel\tPhenotype\tNumber of Carriers\tP\tBeta\tBeta Lower\tBeta Upper\tSomatic\n";
    private Path file(String name,String text) throws IOException {
        Path p=temp.resolve(name);Files.writeString(p,text);return p;
    }
    private List<Map<String,String>> rows(String name) throws IOException {
        var format=org.apache.commons.csv.CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).setIgnoreSurroundingSpaces(false).get();
        try(var src=format.parse(Files.newBufferedReader(temp.resolve(name)))) {
            return src.getRecords().stream().map(r->r.toMap()).toList();
        }
    }
    @Test void preservesNominalSampleFieldsAndAssociationSpecificDenominators() throws Exception {
        String text=META+"A\tbinary\tUnion\tX\tI\tExample \t100\t100\tI\tOne\n"
                +"B\tbinary\t12\t\tII\tOther\t50\t90\tII\tTwo\nQ\tquantitative\t1\t\t\tMeasure\t40\tNA\t\t\n";
        String counts="phenotype\tgenotype\tmodel\tFF\tFT\tTF\tTT\tcarrier\tcase\n"
                +"A\tx\tm\t11\t2\t3\t1\t3\t4\nB\ty\tm\t10\t1\t5\t3\t5\t8\nZ\tz\tm\t0\t2\t4\t0\t2\t4\n";
        PeacokStudy.phenotypes(Map.of("input",file("ids",text).toString(),"counts",file("tab",counts).toString()),temp,new HashMap<>(),new ArrayList<>());
        assertEquals("Example ",rows("phenotypes.tsv").get(0).get("plain_english_name"));
        var ids=rows("phenotypes.tsv");assertEquals("NA",ids.get(0).get("dictionary_binary_total"));assertEquals("140",ids.get(1).get("dictionary_binary_total"));
        assertEquals("NA",ids.get(2).get("controls_count"));var a=rows("contingencies.tsv");
        assertEquals("17",a.get(0).get("analysis_total"));assertEquals("literal_100_100",a.get(0).get("dictionary_margin_comparison"));
        assertEquals("mismatch",a.get(1).get("reported_carriers_check"));assertEquals("unmatched",a.get(2).get("dictionary_status"));
    }
    @Test void rejectsDuplicatedPhenotypeIds() throws Exception {
        String line="A\tbinary\t1\t\t\t\t8\t4\t\t\n";
        var opts=Map.of("input",file("bad",META+line+line).toString());
        assertThrows(IOException.class,()->PeacokStudy.phenotypes(opts,temp,new HashMap<>(),new ArrayList<>()));
    }
    private static String add(String gene,String model,String pheno,String p,int somatic){
        return gene+"\t"+model+"\t"+pheno+"\t8\t"+p+"\t.12\t0\t1\t"+somatic+"\n";
    }
    @Test void appliesPairedStrictPc2ThresholdRetainsTiesAndMissingEvidence() throws Exception {
        var s=BURDEN+add("G","A","PC1","1e-8",0)+add("G","B","PC1","1e-8",0)
                +add("G","A","PC2","0.01",0)+add("G","C","PC1","1e-12",0)+add("G","C","PC2","1e-8",0)
                +add("S","X","PC1","1e-16",1)+add("S","X","PC2",".04",1)+add("NO","X","PC2",".01",0);
        var opts=Map.of("input",file("data",s).toString());
        Map<String,Object> m=new HashMap<>();PeacokStudy.burdens(opts,temp,m,new ArrayList<>());
        var best=rows("best.tsv");assertEquals(2,best.size());
        assertEquals("measured_pc2_pass",best.get(0).get("status"));assertEquals("pc2_unreported_in_hits",best.get(1).get("status"));
        assertEquals("C",rows("released-best.tsv").get(0).get("model"));
        assertEquals("G",rows("figure2-reconstruction.tsv").get(0).get("gene"));
        assertEquals(1L,m.get("pc2_without_pc1"));assertEquals("measured_pc2_excluded",rows("models.tsv").get(2).get("status"));
        var complete=new HashMap<>(opts);complete.put("coverage","complete");
        assertThrows(IOException.class,()->PeacokStudy.burdens(complete,temp,new HashMap<>(),new ArrayList<>()));
    }
}
