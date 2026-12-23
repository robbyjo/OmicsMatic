/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.StringReader;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class GtfImportTest {
    private static final String ROW = "chrY\tHAVANA\texon\t1\t8\t.\t+\t.\t";

    private static BufferedReader input(String data) {
        return new BufferedReader(new StringReader(data));
    }

    private static List<GtfImport.Feature> parse(String data) throws IOException {
        var features = new ArrayList<GtfImport.Feature>();
        try (var in = input(data)) {
            assertEquals(GtfImport.read(in,features::add), features.size());
        }
        return features;
    }

    private static void reject(String record) {
        IOException failure = assertThrows(IOException.class, () -> parse("# header\n" + ROW + ".\n" + record),
                () -> "Accepted malformed GTF record " + record.substring(0,Math.min(record.length(),120)));
        assertTrue(failure.getMessage().contains("GTF line 3."), failure::getMessage);
    }

    @Test void keepsPhysicalRowsAndAllTypesAcrossDirectives() throws Exception {
        String header = "##format: gtf\r\n  # provider\r\n\r\ntrack name=example\r\nbrowser position chrY:1-8\r\n";
        String gene = "chrY\t.\tgene\t1\t8\t.\t.\t.\tgene_id \"ENSG001.4_PAR_Y\";\r\n";
        String cds = "chrY\tENSEMBL\tCDS\t3\t3\t-2.25e-3\t-\t2\t.\r\n";
        var data = parse(header + gene + cds + ROW + "exon_number 2;");
        assertEquals(List.of(6L,7L,8L),data.stream().map(GtfImport.Feature::line).toList());
        assertEquals(new GtfImport.Feature(6,"chrY",".","gene",1,8,null,"*",null,
                Map.of("gene_id",List.of("ENSG001.4_PAR_Y"))),data.get(0));
        assertEquals(new GtfImport.Feature(7,"chrY","ENSEMBL","CDS",3,3,-0.00225,"-",2,Map.of()),
                data.get(1));
        assertEquals("exon",data.get(2).type());
        assertEquals("+",data.get(2).strand());
    }

    @Test void exactValuesKeysRepeatedPairsAndNoSharedMutableState() throws Exception {
        String attributes = "gene_id \"ENSG00001.003\";tag \"basic\"; level 2; exon_number 01; "
                + "tag \"CCDS\"; gene_name \"A B\"; tag \"basic\"; gene_name \"B\"; ";
        var rows = parse(ROW + attributes + "\n" + ROW + "gene_id \"ENSG00001.003\";");
        var first = rows.get(0).attributes();
        assertEquals(List.of("gene_id","tag","level","exon_number","gene_name"),List.copyOf(first.keySet()));
        assertEquals(List.of("basic","CCDS","basic"),first.get("tag"));
        assertEquals(List.of("2"),first.get("level"));
        assertEquals(List.of("01"),first.get("exon_number"));
        assertEquals(List.of("A B","B"),first.get("gene_name"));
        assertEquals(Map.of("gene_id",List.of("ENSG00001.003")),rows.get(1).attributes());
        assertThrows(UnsupportedOperationException.class, () -> first.get("tag").add("later"));
        assertThrows(UnsupportedOperationException.class, () -> first.get("level").clear());
        assertThrows(UnsupportedOperationException.class, () -> first.put("tag",List.of("changed")));
    }

    @Test void quotesProtectDelimitersAndPreserveUnknownEscapeSequences() throws Exception {
        String attributes = "  note   \"  β; # = \\\"name\\\" \\\\ \\t  \" ; zero \"\"; path \"x\\\\\"; "
                + "more-data   alpha_1; a:b \".\"; a.b NA";
        var fields = parse(ROW + attributes).get(0).attributes();
        assertEquals(List.of("  β; # = \"name\" \\ \\t  "),fields.get("note"));
        assertEquals(List.of(""),fields.get("zero"));
        assertEquals(List.of("x\\"),fields.get("path"));
        assertEquals(List.of("alpha_1"),fields.get("more-data"));
        assertEquals(List.of("."),fields.get("a:b"));
        assertEquals(List.of("NA"),fields.get("a.b"));
    }

    @Test void noFilteringOrCoalescingOfIdenticalFeaturesAndNoImplicitParents() throws Exception {
        var data = parse((ROW + " . \n").repeat(3));
        assertEquals(3,data.size());
        assertTrue(data.stream().allMatch(f -> f.attributes().isEmpty()));
        assertTrue(parse("# header only\n\n").isEmpty());
        assertTrue(parse("").isEmpty());
    }

    @Test void numericBoundariesAndDirectiveWordsAsContigNames() throws Exception {
        var data = parse("track\tX\tUTR\t2147483647\t2147483647\t+.25\t.\t0\t.\n"
                + "browser\tX\tstart_codon\t01\t3\t4.\t+\t1\t.");
        assertEquals(Integer.MAX_VALUE,data.get(0).end());
        assertEquals(Double.valueOf(0.25),data.get(0).score());
        assertEquals(Integer.valueOf(0),data.get(0).phase());
        assertEquals(1,data.get(1).start());
        assertEquals(Integer.valueOf(1),data.get(1).phase());
        assertEquals(Double.valueOf(4.0),data.get(1).score());
    }

    @Test void sinkCanStopWithoutConsumingOrClosingTheNextRecord() throws Exception {
        var stop = new IOException("stop here");
        try (var in = input(ROW + ".\ninvalid second record\n")) {
            assertSame(stop,assertThrows(IOException.class, () -> GtfImport.read(in, f -> { throw stop; })));
            assertEquals("invalid second record",in.readLine());
        }
    }

    @Test void rejectsInvalidColumnCountsMissingNamesAndCorruptRecords() {
        reject(ROW);
        reject(ROW + ".\t");
        reject(ROW + "gene_id \"A\tB\";");
        reject(ROW + "   ");
        reject(ROW.replace("chrY","") + ".");
        reject(ROW.replace("HAVANA","") + ".");
        reject(ROW.replace("exon",".") + ".");
        reject(ROW.replace("chrY","chr Y") + ".");
        reject(ROW + "gene_id \"A\0B\";");
        reject(ROW + "gene_name \"\uFFFD\";");
        reject(ROW + "note \"" + "a".repeat(2_000_000) + "\";");
    }

    @Test void rejectsInvalidCoordinatesIncludingOverflow() {
        for (String pair : List.of("0\t1","2\t1","1\t0","1\t2147483648","-1\t5","1e2\t200",
                "01\t.1"," \t3","1\t","1\t2 ","+1\t2","1\t."))
            reject(ROW.replace("1\t8",pair) + ".");
    }

    @Test void rejectsNondecimalOrNonfiniteScoresAndInvalidStrandOrPhase() {
        for (String score : List.of("NaN","-Inf","Infinity","1e999","0x1.0p1","2f","1.0 ",".e5",""))
            reject(ROW.replace(".\t+",score + "\t+") + ".");
        for (String strand : List.of("?","*","+-","1",""))
            reject(ROW.replace("+",strand) + ".");
        for (String phase : List.of("3","-1","00","0.0","x",""))
            reject(ROW.replace("+\t.","+\t"+phase) + ".");
    }

    @Test void rejectsIncorrectAttributesAndGff3Syntax() {
        for (String field : List.of("ID=e1;Parent=t", "gene_id = \"g\";", "gene_id", "gene_id ;",
                "note \"unclosed;", "note \"trailing\\\"", "tag \"a\" junk", "tag \"a\"tag \"b\";",
                ";", "tag a;;", "tag a b;", "tag a\"b;", "bad/key \"x\";", ".;"))
            reject(ROW + field);
        reject("##gff-version 3");
    }
}
