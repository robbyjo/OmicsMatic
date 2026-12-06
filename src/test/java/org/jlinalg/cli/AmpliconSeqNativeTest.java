package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class AmpliconSeqNativeTest {
    @TempDir Path root;

    Path put(String name,String data) throws Exception {
        Path p=root.resolve(name);
        Files.writeString(p,data);
        return p;
    }

    @Test void alleleSpecificPileupJoinRetainsDuplicatesIndelsAndOriginalOrder() throws Exception {
        Path calls=put("calls","ID\tAmplicon\tChromosome\tPosition\tRef\tAlt\n"
                +"L\tA\t1\t01\tC\tG\nL\tA\t1\t01\tC\tCT\nL\tA\t1\t1\tC\tG\nL\tA\t1\t2\tA\tC\n");
        Path piles=put("pileup","ID\tAmplicon\tChromosome\tPosition\tReference base\tA count\tC count\tG count\tT count\tDepth\n"
                +"L\tA\t1\t01\tC\t0\t8\t2\t0\t10\nL\tA\t1\t01\tC\t0\t15\t5\t0\t20\n"
                +"L\tA\t1\t2\tA\t0\t1\t0\t0\t0\n");
        Path out=Files.createDirectory(root.resolve("p"));
        var summary=AmpliconSeqNative.run("pileup-fractions",Map.of("variants",calls.toString(),"pileup-counts",piles.toString()),out);
        assertEquals(5,summary.get("output_rows"));
        assertEquals(2,summary.get("matched_input_rows"));
        List<String> rows=Files.readAllLines(out.resolve("variants.tsv"));
        assertEquals(List.of("L\tA\t1\t01\tC\tG\t10\t2\t0.2","L\tA\t1\t01\tC\tG\t20\t5\t0.25",
                "L\tA\t1\t01\tC\tCT\t\t\t","L\tA\t1\t1\tC\tG\t\t\t","L\tA\t1\t2\tA\tC\t0\t1\tInf"),rows.subList(1,6));
    }

    @Test void independentNoiseThresholdsRetainJoinOrderEqualityMissingAndPriorFilters() throws Exception {
        Path calls=put("v","ID\tAmplicon\tChromosome\tPosition\tRef\tAlt\tFilters\tAllele fraction (pileup)\tNote\n"
                +" L \tA\t1\t010\tC\tT\tPASS\t0.1\t\" tag\tA \"\nL\tA\t1\t011\tC\tT\tquality\t0.01\tB\n"
                +"M\tA\t1\t010\tC\tT\tPASS\t\tC\nM\tA\t1\t011\tC\tT\tNA\t0.01\tD\n");
        Path pos=put("loc","Amplicon\tChromosome\tPosition\tRef\tAlt\tAllele fraction threshold\n"
                +"A\t1\t010\tC\tT\t0.1\nA\t1\t010\tC\tT\t0.2\nA\t1\t011\tC\tT\t0.03\n");
        Path lib=put("lib","ID\tRef\tAlt\tAllele fraction threshold\nL\tC\tT\t0.05\nL\tC\tT\t0.15\n");
        Path out=Files.createDirectory(root.resolve("o"));
        var m=AmpliconSeqNative.run("apply-noise",Map.of("variants",calls.toString(),"position-thresholds",pos.toString(),"library-thresholds",lib.toString()),out);
        assertEquals(9,m.get("output_rows"));
        try (var reader=Files.newBufferedReader(out.resolve("variants.tsv"));
             var t=AmpliconSeqNative.TSV.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            var rows=t.getRecords();
            assertEquals(List.of("PASS","library_noise","position_noise","position_noise,library_noise",
                    "quality,position_noise,library_noise","quality,position_noise,library_noise","PASS","PASS",""),
                    rows.stream().map(r->r.get("Filters")).toList());
            assertEquals("tag\tA",rows.get(0).get("Note"));
        }
    }

    @Test void confidenceUsesOriginalCharacterDepthsAndObservedReplicateRows() throws Exception {
        Path calls=put("v","Sample\tAmplicon\tChromosome\tPosition\tRef\tAlt\tID\tFilters\tDepth\tAlt depth\n"
                +"S\tA\t1\t1\tC\tT\tL1\tPASS\t9\t5\nS\tA\t1\t1\tC\tT\tL2\tPASS\t150\t25\n"
                +"S\tA\t1\t10\tC\tG\tL1\tPASS\t99\t6\nS\tA\t1\t2\tC\tT\tL1\tPASS\t150\t10\n"
                +"S\tA\t1\t3\tC\tT\tL1\tPASS\tNA\t6\nS\tA\t1\t4\tC\tT\tL1\tother\tNA\t6\n"
                +"S\tB\t1\t1\tC\tT\tL1\tPASS\t100\t5\n");
        Path out=Files.createDirectory(root.resolve("o"));
        AmpliconSeqNative.run("replicate-confidence",Map.of("variants",calls.toString()),out);
        assertEquals(List.of("S\tA\t1\t1\tC\tT\t1\t2\tmedium","S\tA\t1\t10\tC\tG\t1\t1\thigh",
                "S\tA\t1\t2\tC\tT\t0\t1\tlow","S\tA\t1\t3\tC\tT\t\t1\t","S\tA\t1\t4\tC\tT\t0\t1\tlow",
                "S\tB\t1\t1\tC\tT\t1\t1\thigh"),Files.readAllLines(out.resolve("confidence.tsv")).subList(1,7));
    }

    @Test void headerOnlyTablesAndMissingColumnsAreDistinct() throws Exception {
        Path calls=put("empty","Sample\tAmplicon\tChromosome\tPosition\tRef\tAlt\tFilters\tDepth\tAlt depth\n");
        Path out=Files.createDirectory(root.resolve("o"));
        var m=AmpliconSeqNative.run("replicate-confidence",Map.of("variants",calls.toString()),out);
        assertEquals(0,m.get("groups"));
        assertEquals(1,Files.readAllLines(out.resolve("confidence.tsv")).size());
        assertThrows(java.io.IOException.class,()->AmpliconSeqNative.run("replicate-confidence",Map.of("variants",put("bad","Sample\tAlt\n").toString()),out));
    }
}
