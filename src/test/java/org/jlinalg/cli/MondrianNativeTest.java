/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MondrianNativeTest {
    @TempDir Path dir;

    int run(String name, String... args) {
        var a = new ArrayList<>(List.of(args));
        a.addAll(List.of("--out", dir.resolve(name).toString()));
        return MondrianNative.run(a.toArray(String[]::new), System.out, System.err);
    }

    String read(int pred, String lib, String comment, String filtered) {
        return String.join("\t", "" + pred, lib, "f", "1", "A", "!", comment, filtered) + "\n";
    }

    @Test void countsDeduplicateGloballyAfterFilteringAndUseSecondBarcodeToken() throws Exception {
        Path data = Files.writeString(dir.resolve("reads.tsv"), read(11,"a","+r:CB_c:CB_tail","false")
                + read(11,"b","++r:CB_c","false") + read(11,"b","+r2:CB_c","true")
                + read(11,"b","+r2:CB_c","false") + read(11,"b","unknownBarcode","false")
                + read(2,"a","empty:CB_","false") + read(2,"a","q:CB_x","false"));
        assertEquals(0, run("out", "cell-counts","--reads", data.toString()));
        assertEquals(List.of("prediction_id\tcell_id\tread_count","2\t\t1","2\tx\t1","11\tc\t2"),
                Files.readAllLines(dir.resolve("out/cell-counts.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("no :CB_"));
        assertFalse(Files.exists(dir.resolve("out/dedup.sqlite")));
    }

    @Test void malformedSourcesFailAtomicallyAndMissingInputsSkip() throws Exception {
        Path input = Files.writeString(dir.resolve("reads"), read(1,"a","r:CB_c","0") + read(2,"a","r:CB_c","false"));
        assertEquals(2, run("mixed","cell-counts","--reads",input.toString()));
        assertFalse(Files.exists(dir.resolve("mixed/cell-counts.tsv")));
        assertTrue(Files.readString(dir.resolve("mixed/WARNINGS.md")).contains("Mixed Boolean and numeric"));
        assertEquals(3,run("absent","cell-counts","--reads",dir.resolve("absent-input").toString()));
    }

    private JsonObject alignment() {
        var root = new JsonObject();
        var reference = new JsonObject();
        reference.addProperty("genome_name","human"); reference.addProperty("genome_version","GRCh37");
        for (String key : List.of("reference","reference_fa_fai","reference_fa_amb","reference_fa_ann",
                "reference_fa_bwt","reference_fa_pac","reference_fa_sa")) reference.addProperty(key,"gs://example/" + key);
        root.add("AlignmentWorkflow.reference",reference);
        root.add("AlignmentWorkflow.supplementary_references",new com.google.gson.JsonArray());
        root.addProperty("AlignmentWorkflow.metadata_yaml","metadata.yaml");
        root.add("AlignmentWorkflow.fastq_files",com.google.gson.JsonParser.parseString("""
                [{"cell_id":"SA-1","lanes":[{"lane_id":"L001","flowcell_id":"FL1",
                 "fastq1":"r 1.fq","fastq2":"s3://example/r2.fq"}]}]"""));
        return root;
    }

    @Test void bindingDistinguishesGenomicIdsFileNamesAndRemoteUris() throws Exception {
        var data = alignment();
        var json = Files.writeString(dir.resolve("inputs.json"),data.toString());
        assertEquals(0,run("list","manifest","--inputs",json.toString()));
        assertThrows(NoSuchFileException.class, () -> MondrianNativeManifest.bind(json, "AlignmentWorkflow"));
        Files.writeString(dir.resolve("metadata.yaml"),"meta: test");
        Path fastq = Files.writeString(dir.resolve("r 1.fq"),"").toRealPath();
        var bound=MondrianNativeManifest.bind(json,"AlignmentWorkflow");
        var cell=bound.getAsJsonArray("AlignmentWorkflow.fastq_files").get(0).getAsJsonObject();
        assertEquals("SA-1",cell.get("cell_id").getAsString());
        var lane=cell.getAsJsonArray("lanes").get(0).getAsJsonObject();
        assertEquals(fastq.toString(),lane.get("fastq1").getAsString());
        assertEquals("s3://example/r2.fq",lane.get("fastq2").getAsString());
        assertThrows(java.io.IOException.class, () -> MondrianNativeManifest.bind(json,"DestructWorkflow"));
        data.addProperty("AlignmentWorkflow.filename_prefix","invalid space");
        Files.writeString(json,data.toString());
        assertThrows(java.io.IOException.class, () -> MondrianNativeManifest.bind(json,"AlignmentWorkflow"));
    }

    @Test void vcfUsesSignedLengthsSelfMateIdsAndSourceReportedMissingValues() throws Exception {
        var data=Files.writeString(dir.resolve("calls.tsv"), "prediction_id\tchromosome_1\tstrand_1\tposition_1\tchromosome_2\tstrand_2\tposition_2\ttype\tnum_reads\n"
                + "D\t2\t-\t31\t2\t+\t10\tdeletion\t7\nT\t2\t+\t8\t1\t-\t9\ttranslocation\t3\n");
        assertEquals(2,run("missing","vcf-records","--breakpoints",data.toString()));
        assertFalse(Files.exists(dir.resolve("missing/records.tsv")));
        assertEquals(0,run("out","vcf-records","--breakpoints",data.toString(),"--missing-rearrangement","true"));
        var lines=Files.readAllLines(dir.resolve("out/records.tsv"));assertEquals(4,lines.size());
        assertTrue(lines.get(1).startsWith("2\t10\tD\tN\t<DEL>\t60\tPASS"));
        assertTrue(lines.get(1).contains("SUPPORT=7;BREAKPOINT_TYPE=deletion;rearrangement_TYPE=.;DESTRUCT_ID=D;STRAND=+-;SVLEN=-21"));
        assertTrue(lines.get(2).contains("N[1:9["));assertTrue(lines.get(2).contains("MATEID=T_A\tGT:DV\t./.:2"));
        assertTrue(lines.get(3).contains("]2:8]N"));assertTrue(lines.get(3).contains("MATEID=T_B"));
    }
}
