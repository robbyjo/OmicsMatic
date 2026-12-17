/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GentrainQualityTest {
    @TempDir Path dir;
    private Path file(String name,String text) throws Exception {
        return Files.writeString(dir.resolve(name),text);
    }
    private Path run(int expected,String result,String... options) throws Exception {
        var args=new java.util.ArrayList<>(List.of("qc","--out",dir.resolve(result).toString()));
        args.addAll(Arrays.asList(options));var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(expected,GentrainCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        return dir.resolve(result);
    }
    @Test void inclusiveDecimalsSeparateMeasuresAndCollapseConsistentReplicates() throws Exception {
        var markers=file("markers.csv","[Header],,\nIgnored,yes\n[Data],,\nSNP Name,GenTrain Score,GC Score\nrs1,.700,0\nrs2,.69999999999999999,1\nrs1,7e-1,.2\nrs3,NA,.8\n");
        var samples=file("samples.tsv","Sample ID\tCall Rate\ns1\t95%\ns2\t94.999999999999999%\ns3\t0.97\n");
        var r=run(0,"qc","--markers",markers.toString(),"--samples",samples.toString());
        assertEquals(List.of("rs1"),Files.readAllLines(r.resolve("retained-markers.txt")));
        assertEquals(List.of("rs2","rs3"),Files.readAllLines(r.resolve("excluded-markers.txt")));
        assertEquals(List.of("s1","s3"),Files.readAllLines(r.resolve("retained-samples.txt")));
        assertTrue(Files.readString(r.resolve("markers.tsv")).contains("rs3\tNA\tmissing"));
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("missing scores"));
    }
    @Test void acceptsCompressedRenamedScoreAndExplicitPercentUnit() throws Exception {
        Path markers=dir.resolve("legacy");
        try(var out=new GZIPOutputStream(Files.newOutputStream(markers))) {
            out.write("ID_REF,GTS,VALUE\n\"probe,1\",0.84,0.02\n".getBytes(StandardCharsets.UTF_8));
        }
        var samples=file("samples.csv","sample,call_rate\ns,95\nt,94.95\n");
        var r=run(0,"custom","--markers",markers.toString(),"--marker-id-column","ID_REF","--score-column","GTS",
                "--samples",samples.toString(),"--call-rate-unit","percent");
        assertEquals(List.of("probe,1"),Files.readAllLines(r.resolve("retained-markers.txt")));
        assertEquals(List.of("s"),Files.readAllLines(r.resolve("retained-samples.txt")));
    }
    @Test void rejectsConflictingBatchesConfusedAxesAndMalformedUnits() throws Exception {
        var a=file("mixed.tsv","marker\tgentrain_score\nx\t.8\nx\t.6\n");
        var r=run(2,"batch","--markers",a.toString());
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("batches"));
        assertFalse(Files.exists(r.resolve("markers.tsv")));
        var b=file("calls.tsv","marker\tGC Score\nx\t1\n");
        assertTrue(Files.readString(run(2,"gc","--markers",b.toString(),"--score-column","GC Score").resolve("WARNINGS.md")).contains("different metric"));
        var c=file("rates.tsv","sample\tcall_rate\nx\t95\n");
        assertTrue(Files.readString(run(2,"range","--samples",c.toString()).resolve("WARNINGS.md")).contains("--call-rate-unit percent"));
    }
    @Test void missingSecondFileSkipsWithoutLeavingFirstAxisResults() throws Exception {
        var a=file("scores.tsv","Name\tGenTrain Score\nx\t1\n");
        var r=run(3,"skip","--markers",a.toString(),"--samples",dir.resolve("missing").toString());
        assertFalse(Files.exists(r.resolve("retained-markers.txt")));
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("missing"));
    }
}
