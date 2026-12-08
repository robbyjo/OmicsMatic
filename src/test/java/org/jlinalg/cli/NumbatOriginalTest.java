package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NumbatOriginalTest {
    @TempDir Path temp;
    private static final String HEADER="status\tupstream_outcome\tlast_clone_iteration\tinput_genes\tinput_cells\tphased_observations\tfinal_cells\tfinal_segments\tfinal_cell_segments\n";

    @Test void preservesSourceDefaultsAndSeparateNniCoreCount() {
        var s=NumbatOriginal.settings(Map.of("cores","4"));
        assertEquals("4",s.get("nni-cores"));
        assertEquals("50",s.get("min-cells"));
        assertEquals("true",s.get("plot"));
        assertEquals("2",s.get("max-iter"));
        assertEquals("1",NumbatOriginal.settings(Map.of("cores","4","nni-cores","1")).get("nni-cores"));
        Map.of("genome","unknown","gamma","0","transition-prob","1","max-entropy","1.1").forEach((key,value)->
            assertThrows(IllegalArgumentException.class,()->NumbatOriginal.settings(Map.of(key,value))));
    }

    @Test void rejectsAFalseSuccessAndRecognizesSourceNoResult() throws Exception {
        Files.createDirectory(temp.resolve("original"));
        Files.writeString(temp.resolve("original/log.txt"),"Original log\n");
        Files.writeString(temp.resolve("fit-status.tsv"),HEADER+"complete\tSuccess\t1\t100\t5\t56\t5\t2\t10\n");
        assertThrows(IOException.class,()->NumbatOriginal.checkStatus(temp));
        Files.writeString(temp.resolve("fit-status.tsv"),HEADER+"no_final_fit\tNo clones remain after filtering by size. Consider reducing min_cells.\t0\t100\t5\t56\t0\t0\t0\n");
        assertEquals("no_final_fit",NumbatOriginal.checkStatus(temp));
    }

    @Test void missingInterpreterSkipsWithRecoveryAndNoScientificProducts() throws Exception {
        Path out=temp.resolve("skipped");
        int code=NumbatOriginal.run("original",new String[]{"--out",out.toString(),"--rscript",temp.resolve("absent-Rscript").toString()},System.out,System.err);
        assertEquals(3,code);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(out.resolve("fit-status.tsv")));
    }
    @Test void helpNamesApplicationAndScoping() {
        var bytes=new ByteArrayOutputStream();
        assertEquals(0,NumbatOriginal.run("original",new String[]{"--help"},new PrintStream(bytes),System.err));
        assertTrue(bytes.toString().contains("phased.tsv.gz"));
        assertTrue(bytes.toString().contains("original/"));
    }
    @Test void reportsScientificBaselineAndCoverageWarningsWithoutPublishingBarcodeDetails() throws Exception {
        Path log=temp.resolve("log.txt");
        Files.writeString(log,"INFO [time] Ready\n"+
            "WARN [time] No balanced segments, using all segments as baseline\n".repeat(2)+
            "WARN [time] High SNP contamination detected (55%)\n"+
            "WARN [time] NAs in distance matrix, filling with 0s\n"+
            "WARN [time] 12 cell(s) failed\nWARN [time] private-cell-barcode\nERROR [time] private-sample-id\n");
        var result=NumbatOriginal.scientificWarnings(log);
        assertEquals(7,result.values().stream().mapToInt(Integer::intValue).sum());
        assertEquals(2,result.entrySet().stream().filter(e->e.getKey().contains("All segments")).findFirst().orElseThrow().getValue().intValue());
        assertTrue(result.toString().contains("contamination"));
        assertTrue(result.toString().contains("missing cell distances"));
        assertFalse(result.toString().contains("private-cell-barcode"));
        assertFalse(result.toString().contains("private-sample-id"));
    }
}
