/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DeepRipeStudyTest {
    @TempDir Path tmp;
    private int run(String op,String... opts) {
        var args=new ArrayList<>(List.of("deepripe",op));args.addAll(List.of(opts));
        return JLinAlgCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private static void part(ZipOutputStream zip,String name,String body) throws IOException {
        zip.putNextEntry(new ZipEntry(name));zip.write(body.getBytes(StandardCharsets.UTF_8));zip.closeEntry();
    }
    private static String sheet(String[][] rows) {
        var xml=new StringBuilder("<worksheet><sheetData>");
        for(int i=0;i<rows.length;i++) {
            xml.append("<row r=\"").append(i+1).append("\">");
            for(int j=0;j<rows[i].length;j++) {
                String cell=rows[i][j];
                if(cell==null) continue;
                String address=String.valueOf((char)('A'+j))+(i+1);
                if(cell.startsWith("=")) xml.append("<c r=\"").append(address).append("\"><v>").append(cell.substring(1)).append("</v></c>");
                else if(cell.startsWith("#")) xml.append("<c r=\"").append(address).append("\" t=\"s\"><v>").append(cell.substring(1)).append("</v></c>");
                else xml.append("<c r=\"").append(address).append("\" t=\"inlineStr\"><is><t>").append(cell).append("</t></is></c>");
            }
            xml.append("</row>");
        }
        return xml.append("</sheetData></worksheet>").toString();
    }
    @Test void readsSourceWorkbookAndKeepsReportedAlleleOrderAndIncompleteRows() throws IOException {
        Path path=tmp.resolve("source.xlsx"),out=tmp.resolve("result");
        String[] names={"CMC_DeepRiPE_RBPs","BGVEX_DeepRiPE_RBPs","CMC_Significant_DeepRiPE_RBPs","BGVEX_Significant_DeepRiPE_RBPs"};
        var workbook=new StringBuilder("<workbook xmlns:r=\"urn:rel\"><sheets>");
        var rel=new StringBuilder("<Relationships>");
        try(var z=new ZipOutputStream(Files.newOutputStream(path))) {
            for(int i=0;i<names.length;i++) {
                workbook.append("<sheet name=\"").append(names[i]).append("\" r:id=\"R").append(i).append("\"/>");
                rel.append("<Relationship Id=\"R").append(i).append("\" Type=\"x/worksheet\" Target=\"worksheets/s").append(i).append(".xml\"/>");
                String[][] content=i<2 ? new String[][]{{"RBP","Model","Variant","Ref_score","Alt_Score"},
                        {"#0","eCLIP_K562_low","chr1_99_99_exon_01_T/C_-","=0.5","=0.25"},
                        {"MTPAP","eCLIP_K562_low","chr1_100_100_exon_02_A/G_+",null,"=0.0"}}
                        : new String[][]{{"RBP","P.Value"},{"MTPAP","=0.02"},{i==2?"X":"Y","=0.04"}};
                part(z,"xl/worksheets/s"+i+".xml",sheet(content));
            }
            part(z,"xl/workbook.xml",workbook.append("</sheets></workbook>").toString());
            part(z,"xl/_rels/workbook.xml.rels",rel.append("<Relationship Id=\"str\" Type=\"x/sharedStrings\" Target=\"sharedStrings.xml\"/></Relationships>").toString());
            part(z,"xl/sharedStrings.xml","<sst><si><r><t>MT</t></r><r><t>PAP</t></r></si></sst>");
        }
        assertEquals(0,run("study-workbook","--workbook",path.toString(),"--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("study-scores.tsv"));
        assertEquals(5,rows.size());assertTrue(rows.get(1).endsWith("\tT\tC\t-\t0.5\t0.25\t-0.25\t0.25\tOK"));
        assertTrue(rows.get(2).endsWith("\tMISSING_SCORE"));
        assertTrue(Files.readString(out.resolve("reported-rbps.tsv")).contains("MTPAP\ttrue\t0.02\ttrue\t0.02\ttrue"));
        assertEquals(2,run("study-workbook","--workbook",path.toString(),"--out",out.toString()));
        assertEquals(rows,Files.readAllLines(out.resolve("study-scores.tsv")));
    }

    private final String header="cohort\tmodel\trbp\tdraw\tpair_id\tcase_variant\tcontrol_variant\tcase_ref_score\tcase_alt_score\tcontrol_ref_score\tcontrol_alt_score\n";
    @Test void matchedRanksSeparateDrawsAndRetainZerosTiesAndMissingValues() throws IOException {
        Path pairs=tmp.resolve("pairs.tsv"),out=tmp.resolve("signed");
        String prefix="CMC\tmodel\tRBP1\t";
        Files.writeString(pairs,header+prefix+"one\ta\tv1\tc1\t0\t0.25\t0\t0\n"
                +prefix+"one\tb\tv2\tc2\t0\t0\t0\t0.25\n"+prefix+"one\tc\tv3\tc3\t0\t0.5\t0\t0\n"
                +prefix+"one\td\tv4\tc4\t0\t0.5\t0\t0.5\n"+prefix+"one\te\tv5\tc5\tNA\t0.5\t0\t0.5\n"
                +prefix+"two\ta\tv1\tc9\t0\t0.25\t0\t0.25\n");
        assertEquals(0,run("paired-disruption","--pairs",pairs.toString(),"--out",out.toString()));
        var stats=Files.readAllLines(out.resolve("signed-rank.tsv"));
        assertEquals(3,stats.size());
        assertTrue(stats.get(1).contains("\tone\t5\t4\t3\t1\t4.5\t0.375\texact_conditional_midrank"));
        assertTrue(stats.get(2).contains("\ttwo\t1\t1\t0\t0\t0.0\tNA\tno_nonzero_pairs"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unavailable scores"));
    }
    @Test void duplicateMatchedPairFailsAndMissingRuntimeSkipsWithoutResults() throws IOException {
        Path pairs=tmp.resolve("dup.tsv"),out=tmp.resolve("dup");
        String line="CMC\tmodel\tx\t1\tp\tcase\tcontrol\t0\t0.5\t0\t0\n";
        Files.writeString(pairs,header+line+line);
        assertEquals(2,run("paired-disruption","--pairs",pairs.toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("paired-effects.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Duplicate pair_id"));
        Path skip=tmp.resolve("skip");
        assertEquals(3,run("predict-original","--panel","original-mbnl1","--runtime-dir",tmp.resolve("absent").toString(),"--out",skip.toString()));
        assertFalse(Files.exists(skip.resolve("predictions.tsv")));
    }
    @Test void normalizesBeforeRemovingBinaryAxesAndRetainsEachSplit() throws IOException {
        Path input=tmp.resolve("shap.tsv"),out=tmp.resolve("importance");
        var lines=new ArrayList<>(List.of("split\tfeature\tscore"));
        for(String id:List.of("large","small")) for(String key:DeepRipeImportance.FEATURES) {
            double score=key.equals("Consequence_missense_variant") && id.equals("large") ? 100 :
                    key.equals("MAF_MB") && id.equals("small") ? 2 :
                    key.equals("DeepRipe_plus_MBNL1_parclip") ? 1 : 0;
            lines.add(id+"\t"+key+"\t"+score);
        }
        Files.write(input,lines);
        assertEquals(0,run("feature-importance","--splits",input.toString(),"--out",out.toString()));
        var aggregate=Files.readAllLines(out.resolve("feature-importance.tsv"));
        assertEquals(35,aggregate.size());
        assertTrue(aggregate.stream().anyMatch(r->r.contains("\tDeepRipe_plus_MBNL1_parclip\t2\t1.0\t50.0\t0.02\ttrue\tRBP-MBNL1")));
        assertTrue(aggregate.stream().anyMatch(r->r.contains("\tConsequence_missense_variant\t2\t50.0\t50.0\t1.0\tfalse\t")));
        assertEquals(69,Files.readAllLines(out.resolve("split-importance.tsv")).size());
        lines.remove(lines.size()-1);Files.write(input,lines);
        Path failed=tmp.resolve("incomplete");
        assertEquals(2,run("feature-importance","--splits",input.toString(),"--out",failed.toString()));
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("alphamissense"));
        assertFalse(Files.exists(failed.resolve("split-importance.tsv")));
    }
    @Test void listsOnlyPackagedStudyIdsAndNamedModelOutputs() throws IOException {
        Path catalog=tmp.resolve("catalog");
        assertEquals(0,run("panels","--panel","original-mbnl1","--out",catalog.toString()));
        var ids=Files.readAllLines(catalog.resolve("ids.tsv"));
        assertEquals("id",ids.get(0));assertEquals(5,ids.size());
        assertEquals(4,new HashSet<>(ids.subList(1,5)).size());
        assertEquals(5,Files.readAllLines(catalog.resolve("variants.tsv")).size());
        assertTrue(Files.readString(catalog.resolve("models.tsv")).contains("MBNL1"));
        Path invalid=tmp.resolve("unknown-panel");
        assertEquals(2,run("panels","--panel","unknown","--out",invalid.toString()));
        assertFalse(Files.exists(invalid.resolve("variants.tsv")));
    }
}
