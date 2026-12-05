/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SnapAtac2CliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream terminal = new ByteArrayOutputStream();
    private int run(String op,String output,String... extra) {
        var args=new ArrayList<>(List.of(op,"--out",dir.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var stream=new PrintStream(terminal)) {return SnapAtac2Cli.run(args.toArray(String[]::new),stream,stream);}
    }
    private String warning(String out)throws IOException {return Files.readString(dir.resolve(out+"/WARNINGS.md"));}
    private Path file(String name)throws IOException{return Files.writeString(dir.resolve(name),"input\n");}

    @Test void exposesSixNormalOperations() {
        try(var stream=new PrintStream(terminal)) {
            assertEquals(0,SnapAtac2Cli.run(new String[]{"--help"},stream,stream));
            for(String op:List.of("qc","qc-native","doublets","gene-activity","cluster","fragments"))
                assertTrue(terminal.toString().contains("snapatac2 "+op+" "));
        }
    }
    @Test void recordsMissingInputAndPreservesDestination() throws IOException {
        assertEquals(3,run("fragments","missing","--bam",dir.resolve("absent").toString()));
        String w=warning("missing");
        assertTrue(w.startsWith("SKIP3.") && terminal.toString().contains("Restore readable --bam"));
        assertFalse(Files.exists(dir.resolve("missing/results")));
        assertEquals(2,run("fragments","missing","--bam",file("a.bam").toString()));
        assertEquals(w,warning("missing"));
    }
    @Test void explainsUnsupportedEditionAndInvalidQcRule() throws IOException {
        assertEquals(2,run("doublets","edition","--version","1.99.99.3","--input","x","--blacklist","y"));
        assertTrue(warning("edition").contains("Use qc or qc-native"));
        assertEquals(2,run("qc-native","rule","--fragments","x","--chrom-sizes","c","--annotation","g","--qc-rule","all"));
        assertTrue(warning("rule").startsWith("FAIL2."));
    }
    @Test void missingRuntimeRecordsExactVersionAndRecovery() throws IOException {
        Path path=file("input");
        assertEquals(3,run("qc","runtime","--version","1.99.99.3","--fragments",path.toString(),
            "--chrom-sizes",path.toString(),"--annotation",path.toString(),"--python",dir.resolve("absent-python").toString()));
        assertTrue(warning("runtime").contains("SNAPATAC2_PYTHON_1_99_99_3"));
        assertFalse(Files.exists(dir.resolve("runtime/results")));
    }

    @Test void detectsChangedProductsAndChecksHeaders() throws IOException {
        Path p=Files.createDirectory(dir.resolve("products"));
        Path t=p.resolve("qc.tsv");
        Files.writeString(t,"barcode\tn_fragment\ttsse\tfrac_dup\tfrac_mito\tkeep\nB\t1\t0\t0\t0\tfalse\n");
        var run=new LinkedHashMap<String,Object>();
        run.put("status","unreportable");run.put("warnings",List.of("No barcodes passed the requested thresholds."));
        run.put("version","2.4.0");run.put("operation","qc-native");
        run.put("outputs_sha256",Map.of("qc.tsv",FollowupSupport.hash(t)));
        Files.writeString(p.resolve("run.json"),RegenieRuntime.json(run));
        var warnings=new ArrayList<String>();
        assertEquals("unreportable",SnapAtac2Cli.verify(p,"qc-native","2.4.0",warnings));
        assertEquals(1,warnings.size());
        Files.writeString(t,"broken\n");
        assertThrows(IOException.class,()->SnapAtac2Cli.verify(p,"qc-native","2.4.0",warnings));
        run.put("outputs_sha256",Map.of("qc.tsv",FollowupSupport.hash(t)));
        Files.writeString(p.resolve("run.json"),RegenieRuntime.json(run));
        assertThrows(IOException.class,()->SnapAtac2Cli.verify(p,"qc-native","2.4.0",warnings));
    }

    @Test void disallowsConflictingBarcodeSourcesAndInvalidThreshold() throws IOException {
        assertEquals(2,run("fragments","bam","--bam","x","--barcode-tag","CB","--barcode-regex","(.*)"));
        assertTrue(warning("bam").contains("one barcode source"));
        assertEquals(2,run("doublets","threshold","--input","x","--blacklist","b","--threshold","NaN"));
        assertTrue(warning("threshold").startsWith("FAIL2."));
    }
}
