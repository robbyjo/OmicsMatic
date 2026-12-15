/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IsafeRankTest {
    @TempDir Path temp;

    @Test void ranksAllRowsWithStableTiesAndKeepsUndefinedRowsLast() throws Exception {
        Path source=temp.resolve("source.tsv.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(source))) {
            out.write(("POS\tiSAFE\tDAF\tchr\tr2_anchor\n"+
                    "100\t0.2\t.1\t2\t.1\n10\tNA\t.2\t2\tNA\n"+
                    "5000002\t.8\t.4\t2\t.4\n100\t.8\t.5\t2\t1\n12\tInf\t.2\t2\t.2\n")
                    .getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var manifest=new HashMap<String,Object>(); var warnings=new ArrayList<String>();
        IsafeRank.run(Map.of("scores",source.toString(),"center","100"),temp,manifest,warnings);
        try (var in=Files.newBufferedReader(temp.resolve("ranked.tsv"));var table=CSVFormat.TDF.parse(in)) {
            var rows=table.getRecords();
            assertEquals(List.of("rank_min","rank_max","source_row","POS","score","DAF","chr","r2"),rows.get(0).toList());
            assertEquals(List.of("1","2","3","5000002","0.8","0.4","2","0.4"),rows.get(1).toList());
            assertEquals(List.of("1","2","4","100","0.8","0.5","2","1.0"),rows.get(2).toList());
            assertEquals(List.of("3","3","1","100","0.2","0.1","2","0.1"),rows.get(3).toList());
            assertEquals(List.of("","","2","10","NA","0.2","2","NA"),rows.get(4).toList());
            assertEquals("5",rows.get(5).get(2));
        }
        assertEquals(2,manifest.get("focal_count"));
        assertEquals("r2_anchor",manifest.get("ld_column"));
        assertEquals(5,manifest.get("source_rows"));
        assertTrue(warnings.stream().anyMatch(t->t.contains("Multiple source rows")));
        var svg=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("scores.svg").toFile());
        assertTrue(svg.getDocumentElement().getTextContent().contains("LD (r2_anchor)"));
        assertTrue(svg.getDocumentElement().getTextContent().contains("Focal 100"));
    }

    @Test void acceptsSafeCsvAndLabelsAnAbsentOrUndefinedFocalPosition() throws Exception {
        Path source=Files.writeString(temp.resolve("single.csv"),"POS,SAFE,DAF\n7,NA,.2\n");
        var warnings=new ArrayList<String>();var manifest=new HashMap<String,Object>();
        IsafeRank.run(Map.of("scores",source.toString(),"center","7"),temp,manifest,warnings);
        assertTrue(warnings.stream().anyMatch(t->t.contains("undefined score and rank")));
        assertTrue(Files.readString(temp.resolve("scores.svg")).contains("No finite scores"));
        Path out=Files.createDirectory(temp.resolve("second"));
        warnings.clear();IsafeRank.run(Map.of("scores",source.toString(),"center","8"),out,manifest,warnings);
        assertEquals(0,manifest.get("focal_count"));
        assertTrue(warnings.stream().anyMatch(t->t.contains("is absent")));
    }

    @Test void validatesScoreIdentityChromosomeAndLdSelection() throws Exception {
        Path input=temp.resolve("scores");var meta=new HashMap<String,Object>();var warnings=new ArrayList<String>();
        var args=new HashMap<>(Map.of("scores",input.toString(),"center","1"));
        for (String content : List.of("POS\tSAFE\tiSAFE\tDAF\n1\t0\t0\t0.1\n",
                "POS\tDAF\n1\t.1\n","POS\tSAFE\tDAF\tchr\n1\t0\t.1\t1\n2\t0\t.1\t2\n",
                "POS\tSAFE\tDAF\n1\tbad\t.1\n","POS\tSAFE\tDAF\n1\t0\t1.1\n")) {
            Files.writeString(input,content);
            assertThrows(IOException.class,()->IsafeRank.run(args,temp,meta,warnings));
        }
        Files.writeString(input,"POS,SAFE,DAF,r2_first,r2_other\n1,-0.0,.2,.6,1\n2,0,.2,.3,.4\n");
        assertThrows(IOException.class,()->IsafeRank.run(args,temp,meta,warnings));
        args.put("ld-column","r2_other");
        IsafeRank.run(args,temp,meta,warnings);
        assertEquals("r2_other",meta.get("ld_column"));
        assertTrue(Files.readString(temp.resolve("ranked.tsv")).contains("1\t2\t1"));
    }
}
