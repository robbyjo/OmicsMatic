/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class Yap168ReadSplitCliTest {
    @TempDir Path temp;
    private Map<String,Object> item(String id,Path input){return new LinkedHashMap<>(Map.of("id",id,"path",input.toString(),"trim_b",0,"size_l",2,"size_r",2,"size_m",1,"gzip_output",false));}
    private Map<String,Object> request(List<?> items){return Map.of("schema_version",1,"profile",Yap168ReadSplitCli.PROFILE,"inputs",items,"limits",Map.of("cohort_wall_ms",60000,"input_files",10,"reads_per_input",100,"records_per_output",300,"file_bytes",100000,"decoded_input_bytes",100000,"decoded_output_bytes",100000,"total_input_bytes",1000000,"total_decoded_output_bytes",1000000,"record_characters",10000));}
    private int run(Map<String,Object> value,Path out)throws IOException {Path request=temp.resolve(UUID.randomUUID()+".json");writeJson(request,value);return Yap168ReadSplitCli.run(new String[]{"--request",request.toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));}
    @Test void completeCohortRetainsLiteralIdsAndCapturedOriginalBytes()throws Exception {
        Path input=Files.writeString(temp.resolve("input.fq"),"@read header\nABCDE\n+\nIIIII\n"),out=temp.resolve("result");assertEquals(0,run(request(List.of(item("cell α ",input),item("second",input))),out));
        var values=list(json(out.resolve("RESULTS.json"),100000));assertEquals(2,values.size());assertEquals("cell α ",object(values.get(0)).get("id"));assertEquals(Files.readString(input),Files.readString(out.resolve("inputs/000001.fastq")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("full headers contain blanks"));
    }
    @Test void invalidLastFileRetainsPriorOutputButNeverAdmitsCompletePrefix()throws Exception {
        Path good=Files.writeString(temp.resolve("good.fq"),"@read\nABCDE\n+\nIIIII\n"),bad=Files.writeString(temp.resolve("bad.fq"),"@incomplete\nAA\n+\n"),out=temp.resolve("failed");
        assertEquals(2,run(request(List.of(item("good",good),item("last",bad))),out));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(Files.exists(out.resolve("outputs/000001.fastq")));assertEquals("FAIL2",object(json(out.resolve("FAILURE.json"),100000)).get("status"));
    }
    @Test void existingDirectoryIsNeverClaimedOrChangedOnFailure()throws Exception {
        Path out=Files.createDirectory(temp.resolve("existing")),keep=Files.writeString(out.resolve("keep"),"unique");
        assertEquals(2,run(request(List.of(item("one",temp.resolve("missing")))),out));assertEquals("unique",Files.readString(keep));try(var files=Files.list(out)){assertEquals(List.of("keep"),files.map(p->p.getFileName().toString()).toList());}
    }
    @Test void missingInputsAndDuplicateLabelsAreFullCohortFailures()throws Exception {
        assertEquals(2,run(request(List.of(item("missing",temp.resolve("not-present")))),temp.resolve("missing-result")));
        Path input=Files.writeString(temp.resolve("input"),"");assertEquals(2,run(request(List.of(item("duplicate",input),item("duplicate",input))),temp.resolve("duplicates")));
    }
}
