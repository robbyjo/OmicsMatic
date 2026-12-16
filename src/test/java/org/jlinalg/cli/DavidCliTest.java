/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DavidCliTest {
    @TempDir Path tmp;
    static final String M="category\tterm\tcount\tlist_total\tpop_hits\tpop_total";
    private String file(String name,String contents) throws Exception {
        return Files.writeString(tmp.resolve(name),contents).toString();
    }
    private int run(String op,String out,String... options) throws Exception {
        var args=new ArrayList<>(List.of(op,"--out",tmp.resolve(out).toString()));
        args.addAll(Arrays.asList(options));
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            return DavidCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
    private List<Map<String,String>> rows(String target) throws Exception {
        List<String> lines=Files.readAllLines(tmp.resolve(target));
        String[] header=lines.get(0).split("\t");
        var rows=new ArrayList<Map<String,String>>();
        for (String line:lines.subList(1,lines.size())) {
            var row=new HashMap<String,String>();
            String[] f=line.split("\t",-1);
            assertEquals(header.length,f.length);
            for (int i=0;i<f.length;i++) row.put(header[i],f[i]);
            rows.add(row);
        }
        return rows;
    }
    @Test void finiteDeepTailAndArchivedSingleMassAreDistinct() throws Exception {
        String input=file("reported.tsv",M+"\nGO\tdevelopment\t925\t2205\t3734\t19068\n");
        assertEquals(0,run("rescore","one","--input",input));
        var r=rows("one/chart.tsv").get(0);
        assertEquals(Math.log10(1.81397370202814e-147),Double.parseDouble(r.get("log10_ease_p")),1e-10);
        assertEquals(1.31256023503467e-147,Double.parseDouble(r.get("jackknife_mass_p")),1e-156);
        assertEquals("NA",r.get("benjamini"));
        assertEquals("NA",r.get("percent"));
    }

    @Test void perCategoryFamilyPrecedesDisplayFiltersAndUsesMappedListForPercent() throws Exception {
        String genes=file("genes","A\nA\nB\nC\nD\nmissing\n"), bg=file("bg","A\nB\nC\nD\nE\nF\nG\nH\n");
        String ann=file("ann","category\tterm\tgene\nC1\talpha\tA\nC1\talpha\tA\nC1\talpha\tB\n"
                +"C1\tfill\tE\nC1\tfill\tF\nC1\tfill\tG\nC1\tfill\tH\nC1\tsolo\tC\nC2\tbeta\tD\n");
        assertEquals(0,run("chart","chart","--genes",genes,"--background",bg,"--annotations",ann,
                "--min-count","2","--max-ease","1"));
        var r=rows("chart/chart.tsv").get(0);
        assertEquals(List.of("2","3","2","7","50.0"),List.of(r.get("count"),r.get("list_total"),
                r.get("pop_hits"),r.get("pop_total"),r.get("percent")));
        assertEquals(11.0/21,Double.parseDouble(r.get("ease_p")),1e-14);
        assertEquals(1.0/7,Double.parseDouble(r.get("fisher_p")),1e-14);
        assertEquals(1,Double.parseDouble(r.get("benjamini")),1e-14);
        assertEquals(1-Math.pow(1-11.0/21,2),Double.parseDouble(r.get("bonferroni_sidak")),1e-14);
        assertEquals(2,rows("chart/genes.tsv").size());
        assertEquals("2",rows("chart/families.tsv").get(0).get("supplied_positive_hit_terms"));
        assertTrue(Files.readString(tmp.resolve("chart/WARNINGS.md")).contains("1 submitted genes"));
    }

    @Test void theAuthorsWorkedExampleProducesAnOverlappingBridgeAndAnOutlier() throws Exception {
        String[] profile={"111111111100000","111111111100000","111111111100000","000011111110000",
                "000001111111111","000001111111111","000001111111111","000100010001000"};
        StringBuilder ann=new StringBuilder("category\tterm\tgene\n");
        StringBuilder ids=new StringBuilder();
        for (int j=0;j<15;j++) {
            ids.append("g").append(j).append('\n');
            for (int i=0;i<8;i++) if (profile[i].charAt(j)=='1')
                ann.append("C\t").append((char)('a'+i)).append("\tg").append(j).append('\n');
        }
        String list=file("g",ids.toString());
        String annotation=file("a",ann.toString());
        assertEquals(0,run("cluster","groups","--genes",list,"--background",list,"--annotations",annotation,
                "--similarity","0.35","--overlap","0","--kappa-precision","two-decimals"));
        var r=rows("groups/clusters.tsv");
        assertEquals(List.of("a","b","c","d","d","e","f","g"),r.stream().map(x->x.get("term")).toList());
        assertEquals(2,r.stream().map(x->x.get("cluster")).distinct().count());
        var bridge=rows("groups/similarity.tsv").stream().filter(x->x.get("term1").equals("a")&&x.get("term2").equals("d")).findFirst().orElseThrow();
        assertEquals(8.0/23,Double.parseDouble(bridge.get("kappa")),1e-15);
        assertEquals(0.35,Double.parseDouble(bridge.get("comparison_kappa")));
        assertEquals(0,run("cluster","exact","--genes",list,"--background",list,"--annotations",annotation,"--similarity","0.35","--overlap","0"));
        assertEquals(List.of("a","b","c","e","f","g"),rows("exact/clusters.tsv").stream().map(x->x.get("term")).toList());
        assertTrue(Double.isNaN(DavidClusters.kappa(5,5,5,5)));
    }

    @Test void suppliedClusterMembershipCanRepeatTermsAndSingletonEaseIsOne() throws Exception {
        String in=file("margin-group",M+"\tcluster\nC\ta\t1\t4\t1\t10\tA\n"
                +"C\tb\t3\t4\t4\t10\tA\nC\tb\t3\t4\t4\t10\tB\n");
        assertEquals(0,run("rescore","gs","--input",in,"--mapped-total","5","--complete-family","true"));
        var table=rows("gs/chart.tsv");
        assertEquals(2,table.size());
        assertEquals(1,Double.parseDouble(table.get(0).get("ease_p")));
        assertEquals("20.0",table.get(0).get("percent"));
        var cs=rows("gs/clusters.tsv");
        assertEquals(3,cs.size());
        double a=Double.parseDouble(cs.get(0).get("enrichment_score")),b=Double.parseDouble(cs.get(2).get("enrichment_score"));
        assertEquals(b/2,a,1e-14);
    }

    @Test void invalidMarginsOrMissingInputsPublishActionableStatusOnly() throws Exception {
        String in=file("invalid",M+"\nC\ta\t3\t5\t7\t8\n");
        assertEquals(2,run("rescore","bad","--input",in));
        assertFalse(Files.exists(tmp.resolve("bad/chart.tsv")));
        assertTrue(Files.readString(tmp.resolve("bad/WARNINGS.md")).contains("Invalid 2-by-2"));
        assertEquals(3,run("rescore","skip","--input",tmp.resolve("missing-file").toString()));
        assertFalse(Files.exists(tmp.resolve("skip/chart.tsv")));
    }
}
