package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RibowaltzOriginalTest {
    @TempDir Path tmp;
    private int execute(Path out,String... opts){
        List<String> a=new ArrayList<>(List.of(opts));a.add("--out");a.add(out.toString());
        try(var sink=new PrintStream(OutputStream.nullOutputStream())){return RibowaltzOriginal.run(a.toArray(String[]::new),sink,sink);}
    }
    @Test void helpAndWorkerArePackaged() throws Exception {
        var bytes=new ByteArrayOutputStream();
        try(var out=new PrintStream(bytes)){assertEquals(0,RibowaltzOriginal.run(new String[]{"--help"},out,out));}
        assertTrue(bytes.toString().contains("transcript coordinates"));assertTrue(bytes.toString().contains("region-frames.tsv"));
        try(var script=RibowaltzOriginal.class.getResourceAsStream("/org/jlinalg/ribowaltz/run.R")){
            assertNotNull(script);var text=new String(script.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
            assertTrue(text.contains("riboWaltz::psite_info"));assertTrue(text.contains("counts$final_reads==0L"));
        }
    }
    @Test void failedValidationPreservesDiagnosis() throws Exception {
        List<List<String>> opts=List.of(List.of("--reads","a","--bams","b","--annotation","c"),List.of("--reads","x","--annotation","a","--gtf","b"),
           List.of("--reads","a","--annotation","b","--length-filter","custom"),List.of("--reads","a","--annotation","b","--periodicity-threshold","50"),
           List.of("--reads","a","--annotation","b","--extremity","middle"),List.of("--reads","a","--annotation","b","--release","master"));
        int i=0;for(var x:opts){var d=tmp.resolve("invalid"+(++i));assertEquals(2,execute(d,x.toArray(String[]::new)));assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("FAIL2"));assertFalse(Files.exists(d.resolve("offsets.tsv")));}
    }
    @Test void missingReadAndRuntimeInputsSkip() throws Exception {
        for(String key:List.of("reads","rscript","r-library")){
            var opts=new ArrayList<>(List.of("--reads",tmp.resolve("missing").toString(),"--annotation","unavailable"));
            if(!key.equals("reads")){opts.add("--"+key);opts.add(tmp.resolve("unavailable").toString());}
            var d=tmp.resolve("skip-"+key);assertEquals(3,execute(d,opts.toArray(String[]::new)));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("--"+key));assertFalse(Files.exists(d.resolve("sites.tsv")));
        }
    }
}
