/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NSForestStudyTest {
    @TempDir Path dir;
    private static String row(int n,String... values){
        var b=new StringBuilder("<row r=\""+n+"\">");
        for(int i=0;i<values.length;i++)if(!values[i].isEmpty()) b.append("<c r=\"").append((char)('A'+i)).append(n)
                .append("\" t=\"inlineStr\"><is><t>").append(values[i]).append("</t></is></c>");
        return b.append("</row>").toString();
    }
    private static void part(ZipOutputStream z,String name,String body) throws Exception {
        z.putNextEntry(new ZipEntry(name));z.write(body.getBytes(StandardCharsets.UTF_8));z.closeEntry();
    }
    private Path book(String name,Map<String,String> sheets) throws Exception {
        Path f=dir.resolve(name);StringBuilder book=new StringBuilder("<workbook xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"><sheets>");
        StringBuilder rel=new StringBuilder("<Relationships>");
        try(var z=new ZipOutputStream(Files.newOutputStream(f))){
            int i=0;for(var item:sheets.entrySet()){
                i++;book.append("<sheet name=\"").append(item.getKey()).append("\" r:id=\"r").append(i).append("\"/>");
                rel.append("<Relationship Id=\"r").append(i).append("\" Type=\"r/worksheet\" Target=\"worksheets/s").append(i).append(".xml\"/>");
                part(z,"xl/worksheets/s"+i+".xml","<worksheet><sheetData>"+item.getValue()+"</sheetData></worksheet>");
            }
            part(z,"xl/workbook.xml",book+"</sheets></workbook>");part(z,"xl/_rels/workbook.xml.rels",rel+"</Relationships>");
        }return f;
    }
    private Path markers() throws Exception {
        var sheets=new LinkedHashMap<String,String>();
        for(String age:new String[]{"Paediatric","Adult"}){
            String head=row(1,"","cell_type","feature","F-beta score","Overlap_Aevermann_Hodge","Unique_to_"+(age.equals("Adult")?"adults":"paediatrics"),"non_coding","Marker_for_more_than_one_cell_type");
            sheets.put(age+"_minimal_markers",head+row(2,"1",age.equals("Adult")?"B":"A","G",".5","0","1","0","0"));
        }
        sheets.put("Aevermann_markers_in_our_data",row(1,"Expected_cell_type","Aevermann et al. 2021 Marker gene","p_val","avg_log2FC","pct.1","pct.2","p_val_adj","p_adj_multiple_genes")+row(2,"A","G","0.1","1","1","0","0.2","0.3"));
        return book("markers.xlsx",sheets);
    }
    private Path counts() throws Exception {
        return book("counts.xlsx",Map.of("Number_intersections_top_marker",row(1,"","Shared","Paediatric specific","Adult specific","Total markers","combined total nuclei","total Adult","Total Paed")+row(2,"A","1","0","0","1","5","2","3")+row(3,"B","0","1","0","1","2","1","1")));
    }
    private int run(String... args) {
        return NSForestStudy.run(args,new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));
    }
    @Test void preservesMissingPanelAndIndependentBinaryListsAndOriginalScores() throws Exception {
        String head=row(1,"intersect","paediatric_specific","adult_specific");
        Path b=book("binary.xlsx",Map.of("A",head+row(2,"G"),"B",head+row(2,"","H")));
        Path csv=dir.resolve("original.csv");Files.writeString(csv,"clusterName,markerGene,score\nA,G,0.75\nA,H,0.75\n");
        Path out=dir.resolve("result");
        assertEquals(0,run("study","--markers",markers().toString(),"--counts",counts().toString(),"--binary-markers",b.toString(),
                "--compare-pediatric",csv.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("subtype_scores.tsv")).contains("pediatric\tB\t1\t0\t\t"));
        assertTrue(Files.readString(out.resolve("comparison.tsv")).contains("pediatric\tA\tG\tboth\t.5\t0.75\t0.25\ttrue"));
        assertTrue(Files.readString(out.resolve("binary_markers.tsv")).contains("B\tpediatric_specific\t2\tH"));
    }
    @Test void distinguishesMissingWorkbookFromIncorrectSchema() throws Exception {
        var c=counts();var out=dir.resolve("skip");
        assertEquals(3,run("study","--markers",dir.resolve("missing.xlsx").toString(),"--counts",c.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        var fail=dir.resolve("fail");
        assertEquals(2,run("study","--markers",c.toString(),"--counts",c.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("minimal_markers.tsv")));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("FAIL2"));
    }
}
