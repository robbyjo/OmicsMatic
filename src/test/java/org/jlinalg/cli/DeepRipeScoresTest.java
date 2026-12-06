/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import io.jhdf.HdfFile;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DeepRipeScoresTest {
    @TempDir Path dir;
    private Path file(String name,String body) throws IOException {return Files.writeString(dir.resolve(name),body);}
    private Path out(String name) throws IOException {return Files.createDirectory(dir.resolve(name));}
    private static List<String[]> rows(Path dir) throws IOException {
        return Files.readAllLines(dir.resolve("scores.tsv")).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }
    @Test void readsAuthorSignedWideScoresIncludingMissingAndRefEqualsAlt() throws Exception {
        Path src=file("anno.tsv","id\tchrom\tpos\tref\talt\tDeepRipe_plus_QKI_lip_hg2\tDeepRipe_plus_QKI_clip_k5\tother\n"
                +"a\tchr2\t10\tA\tA\t-0.25\tNA\t8\nb\tchr2\t11\tG\tC\t0.2\t.\t1\n");
        Path products=out("out");
        var result=DeepRipeScores.run(Map.of("scores",src.toString(),"region","2:10-10","rbp","QKI"),products);
        assertEquals(2L,result.get("source_rows"));assertEquals(2L,result.get("same_source_allele_rows"));
        var r=rows(products);assertEquals(2,r.size());assertEquals("HepG2",r.get(0)[8]);
        assertEquals("source_ref_equals_alt",r.get(0)[5]);assertEquals("-0.25",r.get(0)[13]);assertEquals("0.25",r.get(0)[14]);
        assertEquals("",r.get(0)[11]);assertEquals("",r.get(0)[12]);assertEquals("missing",r.get(1)[15]);
    }
    @Test void retainsReportedTranscriptAllelesAndPhysicalAssayLabel() throws Exception {
        Path src=file("paper.csv","RBP,Model,Variant,Ref_score,Alt_Score\n"
                +"MTPAP,eCLIP_K562_low,chr1_17_17_ENSG1.2_exonic_part_number_003_C/T_-,0.7,0.2\n");
        Path output=out("out");DeepRipeScores.run(Map.of("scores",src.toString()),output);
        var row=rows(output).get(0);assertEquals("C",row[3]);assertEquals("T",row[4]);assertEquals("-",row[6]);
        assertEquals("eCLIP_K562_low",row[10]);assertEquals(-0.5,Double.parseDouble(row[13]),1e-14);
        assertEquals(0.5,Double.parseDouble(row[14]),1e-14);assertEquals("source_labelled_alleles",row[5]);
    }
    @Test void sourceCsvRequiresItsModelAndFiltersByExactAlleles() throws Exception {
        Path src=file("raw.csv","chr,pos,Uploaded_variant,ref,alt,ELAVL1\nchr7,33,rsA,C,T,-0.1\nchr7,33,rsB,C,G,0.2\n");
        assertThrows(IOException.class,()->DeepRipeScores.run(Map.of("scores",src.toString()),out("missing")));
        Path keys=file("keys.tsv","chrom\tpos\tref\talt\n7\t33\tC\tG\n");
        Path dest=out("ok");DeepRipeScores.run(Map.of("scores",src.toString(),"model","parclip","variants",keys.toString()),dest);
        var r=rows(dest);assertEquals(1,r.size());assertEquals("rsB",r.get(0)[0]);assertEquals("HEK293",r.get(0)[8]);
    }
    @Test void hdfUsesStoredDifferenceAndAnyChannelBeforeRbpFilter() throws Exception {
        Path input=dir.resolve("plus_scores.h5");
        try(var h=HdfFile.write(input)){
            h.putDataset("labels",new String[]{"QKI","MTPAP_k562"});
            h.putDataset("refscore",new float[][]{{0.7f,0.1f},{0.3f,0.2f}});
            h.putDataset("diffscore",new float[][]{{-0.0625f,0.25f},{0.2f,0.1f}});
        }
        Path ids=file("ids.txt","21:10:D:3\n21:11:G:C\n"),dest=out("ok");
        var o=Map.of("scores",input.toString(),"variant-ids",ids.toString(),"rbp","QKI","min-variant-max-abs","0.25");
        var result=DeepRipeScores.run(o,dest);assertEquals(1L,result.get("score_rows"));
        var row=rows(dest).get(0);assertEquals("encoded_indel",row[5]);assertEquals("",row[3]);assertEquals("",row[12]);
        assertEquals("21:10:D:3",row[0]);assertEquals("-0.0625",row[13]);assertEquals("+",row[6]);
        Files.writeString(ids,"21:10:D:3\n");assertThrows(IOException.class,()->DeepRipeScores.run(o,out("short")));
    }
    @Test void readsOriginalPredictionAndRetainsSecondListedGenomeReference() throws Exception {
        Path csv=file("predictions.tsv","id\tassembly\tchromosome\tposition\tstrand\treported_allele1\treported_allele2\tgenome_ref\tmodel\tRBP\tref_score\talt_score\tdelta\n"
                +"observed\thg19\tchr1\t17\t-\tA\tG\tG\teCLIP_HepG2_low\tMTPAP\t0.1\t0.2\t0.09999999403953552\n");
        Path dest=out("prediction");
        DeepRipeScores.run(Map.of("scores",csv.toString()),dest);
        var row=rows(dest).get(0);
        assertEquals("A",row[3]);assertEquals("G",row[4]);assertEquals("-",row[6]);assertEquals("G",row[17]);
        assertEquals("hg19",row[16]);assertEquals("0.09999999403953552",row[13]);
    }
    @Test void readsCombinedStudySheetWithoutCollapsingCohortsOrInventingGenomeAllele() throws Exception {
        String header="cohort\tsource_sheet\tsource_row\tvariant\trbp\tmodel\tchromosome\tstart\tend\tfirst_reported_allele\tsecond_reported_allele\tstrand\treported_ref_score\treported_alt_score\talt_minus_ref_score\n";
        Path csv=file("study-scores.tsv",header+"CMC\tCMC_DeepRiPE_RBPs\t19\tobserved\tQKI\teCLIP_K562_low\tchr1\t17\t17\tG\tA\t+\t0.2\t0.3\t0.1\n");
        Path dest=out("study");DeepRipeScores.run(Map.of("scores",csv.toString()),dest);
        var row=rows(dest).get(0);
        assertEquals("",row[17]);assertEquals("CMC",row[18]);assertEquals("CMC_DeepRiPE_RBPs",row[19]);assertEquals("19",row[20]);
    }
}
