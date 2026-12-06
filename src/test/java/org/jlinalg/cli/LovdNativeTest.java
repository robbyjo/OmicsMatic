/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LovdNativeTest {
    @TempDir Path tmp;
    private static final String VERSION="### LOVD-version 3000-300 ### Gene data download ### To import, do not remove or alter this header ###\n";
    private static String section(String name) {return "## "+name+" ## Do not remove or alter this header ##\n";}
    private static String header(String... names) {return String.join("\t",Arrays.stream(names).map(x->"\"{{"+x+"}}\"").toList())+"\n";}
    private static String example() {
        return VERSION+"# charset = UTF-8\n"+section("Transcripts")+header("id","geneid","id_ncbi","id_ensembl")
                +"00001\tAPC\tNM_000038.6\tENST0001.2\n00002\tAPC\tNM_000038.5\t\n"
                +section("Variants_On_Genome")+"## Count = 3\n"+header("id","VariantOnGenome/DBID","chromosome","VariantOnGenome/DNA","effectid","VariantOnGenome/Classification")
                +"0001\tAPC_000005\t5\tg.1A>G\t97\tuncertain\n2\tAPC_000005\t5\tg.1A>G\t55\tlikely benign\n3\t\t2\tg.1A>G\t00\t\n"
                +section("Variants_On_Transcripts")+header("id","transcriptid","VariantOnTranscript/DNA","effectid")
                +"1\t1\tc.4A>G\t50\n1\t2\tc.4A>G\t75\n2\t1\tc.4A>G\t97\n";
    }
    private Path write(String name,String body) throws IOException {return Files.writeString(tmp.resolve(name),body);}
    private Path out() throws IOException {return Files.createTempDirectory(tmp,"out-");}
    private static List<List<String>> rows(Path path) throws IOException {
        return Files.readAllLines(path).stream().skip(1).map(l->List.of(l.split("\t",-1))).toList();
    }

    @Test void preservesOrderedMultitranscriptMembershipAndIndependentAssertions() throws Exception {
        Path out=out();
        var r=LovdVariants.run(write("export",example()),null,Map.of("genome-class-column","VariantOnGenome/Classification"),out);
        var rows=rows(out.resolve("variants.tsv"));
        assertEquals(4,r.get("selected_rows"));
        assertEquals(List.of("0001","0001","2","3"),rows.stream().map(x->x.get(2)).toList());
        assertEquals(List.of("97","9","7","uncertain"),rows.get(0).subList(11,15));
        assertEquals(List.of("50","5","0",""),rows.get(0).subList(23,27));
        assertEquals("genome_only",rows.get(3).get(1));
        assertEquals("NM_000038.5",rows.get(1).get(18));
        assertEquals("unavailable",r.get("assembly_provenance"));
    }

    @Test void exactQueriesPreserveAllHitsAndMissesAndLiteralAccessionVersions() throws Exception {
        Path out=out();
        Path queries=write("queries","query_id\tnamespace\tvalue\ttranscript\tchromosome\n"
                +"q1\tdbid\tAPC_000005\t\t\nq2\thgvs_c\tc.4A>G\tNM_000038.6\t\nq3\thgvs_c\tc.4A>G\tNM_000038.4\t\n"
                +"q4\trecord_id\t0000002\t\t\nq5\thgvs_g\tg.1A>G\t\t2\nq6\thgvs_c\tc.4A>G\tENST0001.2\t\n");
        var report=LovdVariants.run(write("a",example()),queries,Map.of(),out);
        assertEquals(Map.of("multiple",3,"missing",1,"unique",2),report.get("query_status_counts"));
        var hits=rows(out.resolve("matches.tsv"));
        assertEquals(List.of("1","2","3"),hits.subList(0,3).stream().map(v->v.get(8)).toList());
        assertEquals("missing",hits.get(5).get(6));
        assertEquals("",hits.get(5).get(9));
        assertEquals("3",hits.get(7).get(9));
    }

    @Test void acceptsGzipEmptySectionsAndUnresolvedConversionTranscriptIds() throws Exception {
        String text="## Filter: (gene = IVD)\n# charset = UTF-8\n"+section("Transcripts")+"## Count = 0\n"
                +section("Variants_On_Genome")+header("id","effectid")+"1\t55\n"+section("Variants_On_Transcripts")
                +header("id","transcriptid","VariantOnTranscript/DNA")+"1\t99\tc.345G>T\n";
        Path compressed=tmp.resolve("download");
        try(var g=new GZIPOutputStream(Files.newOutputStream(compressed))) {g.write(text.getBytes(StandardCharsets.UTF_8));}
        Path out=out();
        var r=LovdVariants.run(compressed,null,Map.of(),out);
        var row=rows(out.resolve("variants.tsv")).get(0);
        assertEquals("missing_transcript",row.get(1));assertEquals("99",row.get(16));assertEquals("",row.get(17));
        assertEquals("c.345G>T",row.get(20));assertFalse(((List<?>)r.get("warnings")).isEmpty());
    }

    @Test void readsNativeEscapedFieldsAndOptionalMissingTrailingFields() throws Exception {
        String src=section("Variants_On_Genome")+header("id","VariantOnGenome/Reference","type")
                +"\"001\"\t\"first\\tsecond\\nquote\\\"slash\\\\apostrophe\\'\"\n";
        var data=LovdVariantsExport.read(write("escaped",src));
        var row=data.sections.get("Variants_On_Genome").get(0);
        assertEquals("first\tsecond\nquote\"slash\\apostrophe'",row.get("VariantOnGenome/Reference"));
        assertEquals("",row.get("type"));
    }

    @Test void malformedCountsDuplicateIdsAndUnqualifiedHgvsFailWithActionableMessages() throws Exception {
        assertTrue(assertThrows(IOException.class,()->LovdVariantsExport.read(write("c",example().replace("Count = 3","Count = 4")))).getMessage().contains("Row count"));
        Path a=write("a",example());
        assertTrue(assertThrows(IOException.class,()->LovdVariants.run(a,write("q","query_id\tnamespace\tvalue\none\thgvs_c\tc.4A>G\n"),
                Map.of(),out())).getMessage().contains("requires a transcript"));
        assertTrue(assertThrows(IOException.class,()->LovdVariants.run(a,null,Map.of("genome-class-column","absent"),out())).getMessage().contains("absent"));
        assertTrue(assertThrows(IOException.class,()->LovdVariants.run(write("duplicate",example().replace("2\tAPC_000005","0001\tAPC_000005")),
                null,Map.of(),out())).getMessage().contains("duplicate"));
    }
}
