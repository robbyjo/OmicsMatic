/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GtdbTkSummaryTest {
    private static final String HEADER = "user_genome\tclassification\tclosest_genome_reference\tclosest_genome_reference_radius\tclosest_genome_taxonomy\tclosest_genome_ani\tclosest_genome_af\tclosest_placement_reference\tclosest_placement_radius\tclosest_placement_taxonomy\tclosest_placement_ani\tclosest_placement_af\tpplacer_taxonomy\tclassification_method\tnote\tother_related_references(genome_id,species_name,radius,ANI,AF)\tmsa_percent\ttranslation_table\tred_value\twarnings";
    private static final String DEEP = "d__Bacteria;p__A;c__B;o__C;f__C1;g__G_A;s__G_A sp000001";
    @TempDir Path dir;

    private static String row(String id, String taxonomy, String method) {
        String[] f = new String[20];
        Arrays.fill(f,"N/A"); f[0]=id; f[1]=taxonomy; f[2]="GCF_1"; f[5]="99.037"; f[6]="0.624";
        f[7]="GCA_2"; f[10]="94.52"; f[12]="d__Bacteria;p__A;c__B;o__C;f__C1;g__G;s__";
        f[13]=method; f[14]="incongruent assignments"; f[17]="11"; f[18]="0.8080";
        return String.join("\t",f);
    }

    private int run(String name, String mode, String content) throws Exception {
        Path source=dir.resolve(name+".tsv.gz");
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(source))) {
            gzip.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return GtdbTkSummary.run(new String[]{"summarize","--"+mode,source.toString(),"--out",dir.resolve(name).toString()},System.out,System.err);
    }

    @Test void preservesThreeDistinctTaxonomiesAndSourceMeasurementPrecision() throws Exception {
        String data=row("MAG 01",DEEP,"ani_screen");
        assertEquals(0,run("modern","summary",HEADER+"\n"+data+"\n"));
        var evidence=Files.readAllLines(dir.resolve("modern/evidence.tsv"));
        var header=Arrays.asList(evidence.get(0).split("\t"));
        var cells=evidence.get(1).split("\t",-1);
        assertEquals("99.037",cells[header.indexOf("closest_genome_ani")]);
        assertEquals("94.52",cells[header.indexOf("closest_placement_ani")]);
        assertTrue(cells[header.indexOf("placement_taxonomy")].endsWith(";g__G;s__"));
        assertEquals("0.8080",cells[header.indexOf("red_value")]);
        assertTrue(Files.readString(dir.resolve("modern/classifications.tsv")).contains("MAG 01\t"+DEEP+"\tassigned\tspecies\t"));
        assertTrue(Files.readString(dir.resolve("modern/counts.tsv")).contains("classification_method\tani_screen\t1"));
        assertEquals(Set.of("MAG 01"),GtdbTkSummary.validateSummary(dir.resolve("modern.tsv.gz")));
    }

    @Test void handlesLegacyNewAndReorderedHeadersAndRetainsExtraFields() throws Exception {
        String legacy=HEADER.replace("closest_genome_","fastani_").replace("msa_percent","aa_percent");
        String data=row("a",DEEP,"ANI/Placement");
        var columns=new ArrayList<>(List.of(legacy.split("\t"))); var values=new ArrayList<>(List.of(data.split("\t")));
        int radius=columns.indexOf("closest_placement_radius");columns.remove(radius);values.remove(radius);
        java.util.Collections.reverse(columns);java.util.Collections.reverse(values);
        assertEquals(0,run("legacy","summary",String.join("\t",columns)+"\tfuture_field\n"+String.join("\t",values)+"\tunaltered\n"));
        var lines=Files.readAllLines(dir.resolve("legacy/evidence.tsv"));
        assertTrue(lines.get(0).endsWith("\tfuture_field"));assertTrue(lines.get(1).endsWith("\tunaltered"));
        int i=Arrays.asList(lines.get(0).split("\t")).indexOf("closest_placement_radius");
        assertEquals("",lines.get(1).split("\t",-1)[i]);
        assertEquals(0,run("current","summary",HEADER.replace("pplacer_taxonomy","placement_taxonomy")+"\n"+data+"\n"));
    }

    @Test void countsNamedRanksAndDistinctLineagesWithIdenticalLabels() throws Exception {
        String a="d__Archaea;p__P;c__;o__;f__;g__G;s__";
        String b="d__Bacteria;p__P;c__;o__;f__;g__G;s__";
        assertEquals(0,run("tax","taxonomy","A\t"+a+"\nB\t"+b+"\nC\t"+a+"\nD\td__;p__;c__;o__;f__;g__;s__\n"));
        var ranks=Files.readAllLines(dir.resolve("tax/ranks.tsv"));
        assertTrue(ranks.contains("genus\t3\t1\t1\t2"));
        assertTrue(ranks.contains("domain\t3\t1\t2\t2"));
        assertTrue(ranks.contains("species\t0\t4\t0\t0"));
        assertTrue(Files.readString(dir.resolve("tax/lineages.tsv")).contains("genus\td__Archaea;p__P;c__;o__;f__;g__G\t2"));
        assertFalse(Files.exists(dir.resolve("tax/evidence.tsv")));
        assertTrue(Files.readString(dir.resolve("tax/counts.tsv")).contains("total\tall\t4"));
    }

    @Test void separatesFailedGenomeLabelsFromEmptyOrUnassignedRanks() throws Exception {
        List<String> statuses=List.of("Unclassified","Unclassified Bacteria","Unclassified Archaea","","N/A");
        List<String> rows=new ArrayList<>();
        for (int i=0;i<statuses.size();i++) {
            var fields=row("G"+i,statuses.get(i),"N/A").split("\t",-1);fields[19]="No markers";
            rows.add(String.join("\t",fields));
        }
        assertEquals(0,run("failures","summary",HEADER+"\n"+String.join("\n",rows)+"\n"));
        assertEquals(new HashSet<>(List.of("G0","G1","G2","G3","G4")),GtdbTkSummary.validateSummary(dir.resolve("failures.tsv.gz")));
        String counts=Files.readString(dir.resolve("failures/counts.tsv"));
        assertTrue(counts.contains("status\tunclassified\t3")); assertTrue(counts.contains("status\tmissing\t2"));
        assertTrue(Files.readString(dir.resolve("failures/ranks.tsv")).contains("domain\t0\t5\t0\t0"));
        assertTrue(Files.readString(dir.resolve("failures/WARNINGS.md")).contains("5 genome rows contain original"));
    }

    @Test void validatesNoDataDuplicateIdsAliasesAndMalformedInputAtomically() throws Exception {
        assertEquals(3,run("empty","summary",HEADER+"\n"));
        assertTrue(GtdbTkSummary.validateSummary(dir.resolve("empty.tsv.gz")).isEmpty());
        assertEquals(2,run("collision","summary",HEADER+"\tplacement_taxonomy\n"));
        assertEquals(2,run("short","summary","user_genome\tclassification\nx\t"+DEEP+"\n"));
        assertEquals(2,run("repeat","taxonomy","one\t"+DEEP+"\none\t"+DEEP+"\n"));
        assertEquals(2,run("order","taxonomy","one\t"+DEEP.replace("o__C","c__C")+"\n"));
        assertEquals(2,run("width","taxonomy","one\t"+DEEP+"\textra\n"));
        for (String name : List.of("empty","collision","short","repeat","order","width"))
            assertFalse(Files.exists(dir.resolve(name+"/classifications.tsv")));
        assertEquals(2,GtdbTkSummary.run(new String[]{"summarize","--summary","a","--taxonomy","b","--out","new"},System.out,System.err));
    }
}
