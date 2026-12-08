package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IsoquantOriginalTest {
    @TempDir Path temporary;
    private int execute(String label, String... options) {
        var args = new ArrayList<>(List.of(options)); args.add("--out"); args.add(temporary.resolve(label).toString());
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return IsoquantOriginal.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void helpAndSourceSettings() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) { assertEquals(0,IsoquantOriginal.run(new String[]{"--help"},out,out)); }
        assertTrue(bytes.toString().contains("--splice-correction"));
        var cmd = new ArrayList<String>();
        IsoquantOriginal.appendSettings(cmd, Map.of("splice-correction","none","count-exons","true","full-length","false",
            "report-novel-unspliced","false","data-type","nanopore","annotation","supplied.gtf","threads","2"));
        assertEquals(List.of("--count_exons","--data_type","nanopore","--report_novel_unspliced","false","--splice_correction_strategy","none"),cmd);
    }

    @Test void invalidArgumentsAreDiagnosedBeforeRunning() throws Exception {
        for (String[] bad : List.of(new String[]{"--bam","x","--fastq","y"},new String[]{"--bam","x","--prefix","../target"},
            new String[]{"--bam","x","--no-model-construction","true"},new String[]{"--bam","x","--full-length","maybe"},
            new String[]{"--bam","x","--splice-correction","incorrect"})) {
            var args = new ArrayList<>(List.of("--data-type","nanopore","--reference","ref")); args.addAll(List.of(bad));
            String label = UUID.randomUUID().toString();
            assertEquals(2,execute(label,args.toArray(String[]::new)));
            assertTrue(Files.readString(temporary.resolve(label).resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(temporary.resolve(label).resolve("products.tsv")));
        }
    }

    @Test void missingRuntimeAndInputAreRestorable() throws Exception {
        for (String option : List.of("reference","isoquant")) {
            var args = new ArrayList<>(List.of("--bam","unavailable.bam","--data-type","nanopore","--reference","unavailable.fa"));
            if (option.equals("isoquant")) args.addAll(List.of("--isoquant",temporary.resolve("missing").toString()));
            assertEquals(3,execute(option,args.toArray(String[]::new)));
            assertTrue(Files.readString(temporary.resolve(option).resolve("WARNINGS.md")).contains("--"+option));
        }
    }

    @Test void callerCompletionAndScientificWarningsAreRequired() throws Exception {
        Path log = temporary.resolve("caller.log"); var warnings = new ArrayList<String>();
        Files.writeString(log,"date - WARNING - Duplicated transcript id identifier123 on line 1\nInput GTF seems to be corrupted\n");
        assertThrows(IOException.class,() -> IsoquantOriginal.checkLog(log,255,warnings));
        assertFalse(String.join(" ",warnings).contains("identifier123"));
        Files.writeString(log,"No reads were assigned to isoforms\nPolyA percentage is suspiciously low\n === IsoQuant pipeline finished ===\n");
        IsoquantOriginal.checkLog(log,0,warnings); assertTrue(warnings.stream().anyMatch(x -> x.contains("assigned no reads")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("--polya-requirement")));
        Files.writeString(log,"BAM file example.bam is not indexed, run samtools sort and samtools index\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> IsoquantOriginal.checkLog(log,255,warnings));
        Files.writeString(log,"minimap2 is not found! Make sure that minimap2 is in your PATH\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> IsoquantOriginal.checkLog(log,255,warnings));
        Files.writeString(log,"");
        assertThrows(IOException.class,() -> IsoquantOriginal.checkLog(log,0,warnings));
    }
}
