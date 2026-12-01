/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Literal complete original-program controls; no synthetic replacement of the source outputs. */
final class GwamaWorkflowAuditTest {
    @TempDir Path temporary;
    private static Map<?,?> reference()throws Exception {
        String fresh=System.getenv("OMICS_GWAMA_WORKFLOW_REFERENCE");
        InputStream raw=fresh==null?GwamaWorkflowAuditTest.class.getResourceAsStream("/org/jlinalg/omics/gwama/ORIGINAL-WORKFLOW-REFERENCE.json.gz"):Files.newInputStream(Path.of(fresh));
        assertNotNull(raw);try(var in=new GZIPInputStream(raw)){return object(SimpleJson.parse(new String(in.readAllBytes(),StandardCharsets.UTF_8)));}
    }
    private record Captured(Path root,GwamaWorkflowData.Request request,Map<?,?> sourceCase) { }
    private Captured capture(Map<?,?> reference,Map<?,?> c,String name)throws Exception {
        Path base=temporary.resolve(name).toAbsolutePath();Files.createDirectory(base);Path original=base.resolve("original-inputs"),root=base.resolve("capture");Files.createDirectory(original);Files.createDirectory(root);
        var cohorts=new ArrayList<Object>();int index=0;
        for(Object raw:list(c.get("cohorts"))){var entry=object(raw);Path file=original.resolve("original-"+index++);Files.write(file,Base64.getDecoder().decode(text(entry.get("raw_base64"))));
            var row=new LinkedHashMap<String,Object>();row.put("label",entry.get("label"));row.put("file",file.toString());row.put("reader",entry.get("reader"));row.put("sex",entry.get("sex"));cohorts.add(row);}
        Path map=null;if(c.get("marker_map_base64")!=null){map=original.resolve("map");Files.write(map,Base64.getDecoder().decode(text(c.get("marker_map_base64"))));}
        var request=new LinkedHashMap<String,Object>();request.put("schema_version",1);request.put("operation",GwamaWorkflowData.OPERATION);request.put("edition","2.2.2");request.put("runtime",root.resolve("runtime-binding.json").toString());request.put("cohorts",cohorts);request.put("marker_map",map==null?null:map.toString());request.put("options",c.get("options"));request.put("diagnostic_policy","retain-source-decisions");
        request.put("capacities",Map.ofEntries(Map.entry("maximum_input_bytes",64_000_000),Map.entry("maximum_decoded_bytes",64_000_000),Map.entry("maximum_input_rows",100_000),Map.entry("maximum_markers",10_000),Map.entry("maximum_cohorts",100),Map.entry("maximum_line_bytes",1_000_000),Map.entry("maximum_output_rows",100_000),Map.entry("maximum_output_bytes",128_000_000),Map.entry("maximum_member_bytes",64_000_000),Map.entry("maximum_files",1000),Map.entry("timeout_seconds",120)));
        writeJson(root.resolve("request.json"),request);var r=GwamaWorkflowData.request(root.resolve("request.json"));GwamaWorkflowData.capture(r,root);
        var build=object(reference.get("runtime_build"));String executable=text(list(c.get("original_command")).get(0));
        writeJson(root.resolve("runtime-binding.json"),Map.of("schema_version",1,"profile",GwamaWorkflowRuntime.PROFILE,"system",reference.get("system"),"executable",executable,"binary",build.get("binary"),"source_lock",GwamaWorkflowRuntime.lockPin(),"build",build,"scope","Original full source controls; native audit only"));
        Files.createDirectory(root.resolve("source"));Files.createDirectory(root.resolve("source/worker"));
        for(var e:object(c.get("source_files")).entrySet())Files.write(root.resolve("source/worker/"+text(e.getKey())),Base64.getDecoder().decode(text(e.getValue())));
        writeJson(root.resolve("source/PROCESS.json"),Map.of("process_exit_code",0,"worker_elapsed_millis",1,"owned_processes",List.of(),"command",c.get("original_command")));
        writeJson(root.resolve("SOURCE-EXECUTION.json"),Map.of("schema_version",1,"status","COMPLETE_ORIGINAL_GWAMA_COHORT","profile",GwamaWorkflowRuntime.PROFILE,"system",reference.get("system"),"binary",build.get("binary"),"cohorts",cohorts.size(),"edition","2.2.2","original_source_patched",false,"author_recipe_reproduced",false));
        return new Captured(root,r,c);
    }
    @Test void everyOriginalCohortAndNumericCellIncludingLargePopulation()throws Exception {
        var fixture=reference();assertEquals(22,list(fixture.get("cases")).size());assertEquals(Boolean.FALSE,fixture.get("original_source_patched"));
        long rows=0,variants=0,comparisons=0;
        for(Object raw:list(fixture.get("cases"))){var c=object(raw);var saved=capture(fixture,c,text(c.get("name")));Map<String,Object> result;
            try{result=GwamaWorkflowAudit.audit(saved.root(),saved.request(),true);}catch(Exception error){throw new AssertionError("Complete original case failed: "+c.get("name"),error);}
            assertEquals(integer(c.get("complete_input_rows"),0,Long.MAX_VALUE),result.get("complete_input_rows"));GwamaWorkflowAudit.audit(saved.root(),saved.request(),false);
            rows+=(long)result.get("complete_input_rows");variants+=(long)result.get("retained_variants");comparisons+=(long)result.get("numeric_cells_compared");
        }
        assertEquals(8836,rows);assertTrue(variants>1100);assertTrue(comparisons>12000);
    }
    @Test void nativeAuditRejectsDroppedSourceMarker()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(0)),"dropped");Path table=c.root().resolve("source/worker/original.out");var lines=Files.readAllLines(table);lines.remove(lines.size()-1);Files.writeString(table,String.join("\n",lines)+"\n");
        var error=assertThrows(IOException.class,()->GwamaWorkflowAudit.audit(c.root(),c.request(),true));assertTrue(error.getMessage().contains("omitted a retained marker"));
    }
    @Test void nativeAuditRejectsChangedSourceEffect()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(0)),"effect");Path table=c.root().resolve("source/worker/original.out");var lines=Files.readAllLines(table);String[] cells=lines.get(1).split("\t");cells[4]="123.000000";lines.set(1,String.join("\t",cells));Files.writeString(table,String.join("\n",lines)+"\n");
        assertThrows(IOException.class,()->GwamaWorkflowAudit.audit(c.root(),c.request(),true));
    }
    @Test void nativeVerificationRecomputesTablesRatherThanTrustingInventory()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(0)),"native");GwamaWorkflowAudit.audit(c.root(),c.request(),true);
        Files.writeString(c.root().resolve("native/contributions.jsonl"),"{}\n");assertThrows(IOException.class,()->GwamaWorkflowAudit.audit(c.root(),c.request(),false));
    }
    @Test void sourceErrorRejectionsNeedExplicitAdmission()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(0)),"errors");var request=new LinkedHashMap<String,Object>();for(var e:object(json(c.root().resolve("request.json"),4_194_304)).entrySet())request.put(text(e.getKey()),e.getValue());request.put("diagnostic_policy","reject-source-errors");
        assertThrows(IOException.class,()->GwamaWorkflowAudit.audit(c.root(),GwamaWorkflowData.request(request),true));
    }
    @Test void completeCohortCensusRejectsMalformedSuffix()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(0)),"suffix");Files.writeString(c.root().resolve("inputs/cohort-2.txt"),"late A C + .2 100 NaN .1 0 .9\n",StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->GwamaWorkflowAudit.preflight(c.root(),c.request(),text(f.get("system"))));
    }
    @Test void originalZeroTailCannotUseBroadPrintedExponentTolerance()throws Exception {
        assertThrows(IOException.class,()->GwamaWorkflowAudit.comparison("0.00E+00",1e-30,"p-value"));
        assertEquals("PASS_EXACT_ZERO_TAIL",GwamaWorkflowAudit.comparison("0.00E+00",0,"p-value").get("status"));
        assertEquals("RETAINED_Q_TAIL_CANCELLATION_DIFFERENCE",GwamaWorkflowAudit.comparison("0.00E+00",1e-16,"q_p-value").get("status"));
    }
    @Test void undefinedSexGcPopulationCannotPassAsSuccessfulAnalysis()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(15)),"undefined-sex-gc");
        for(int i=0;i<4;i++){Path file=c.root().resolve("inputs/cohort-"+i+".txt");var lines=Files.readAllLines(file);Files.write(file,lines.subList(0,3));}
        var error=assertThrows(IOException.class,()->GwamaWorkflowAudit.preflight(c.root(),c.request(),text(f.get("system"))));assertTrue(error.getMessage().contains("two retained markers"));
    }
    @Test void sourceGcFormattingOverflowFailsBeforeOriginalExecution()throws Exception {
        var f=reference();var c=capture(f,object(list(f.get("cases")).get(2)),"gc-buffer");
        Files.writeString(c.root().resolve("inputs/cohort-0.txt"),"MARKERNAME EA NEA BETA SE\nx A C 1000 .1\ny A C 1000 .1\n");
        var error=assertThrows(IOException.class,()->GwamaWorkflowAudit.preflight(c.root(),c.request(),text(f.get("system"))));assertTrue(error.getMessage().contains("11-byte sprintf buffer"));
    }
}
