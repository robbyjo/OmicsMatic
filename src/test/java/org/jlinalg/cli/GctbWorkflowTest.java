/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GctbWorkflowTest {
    @TempDir Path temporary;
    @Test void originalLibcAtOfPrefixAndSignedZeroCases(){
        // Native glibc atof -> float on the actual Linux provider, not Java-generated expectations.
        String[][] cases={{"0","00000000"},{"-0","80000000"},{"0.066138","3d87735c"},{"1.23456789","3f9e0652"},{"NA","00000000"},{"-NA","00000000"},{"1e-3junk","3a83126f"},{"1e+","3f800000"},{"0x1.8p2","40c00000"},{"-0x1.8","bfc00000"},{"0x","00000000"},{"inf","7f800000"},{"-Infinity","ff800000"},{"1e400","7f800000"},{"-1e-400","80000000"},{"+","00000000"},{".5x","3f000000"},{"123,456","42f60000"},{"0x1p","3f800000"},{"0x1.2p-3tail","3e100000"}};
        for(String[] c:cases)assertEquals(c[1],String.format("%08x",Float.floatToRawIntBits(GctbSourceNumbers.atof(c[0]).value())),c[0]);
        for(String c:List.of("NaN","-nan(payload)"))assertTrue(Float.isNaN(GctbSourceNumbers.atof(c).value()));
        assertTrue(GctbSourceNumbers.atof("NA").discardedOrUnrecognizedText());assertTrue(GctbSourceNumbers.atof("1e+suffix").discardedOrUnrecognizedText());assertFalse(GctbSourceNumbers.atof("-0x1.8p2").discardedOrUnrecognizedText());
    }
    private Map<String,Object> request(){
        var r=new LinkedHashMap<String,Object>();r.put("schema_version",1);r.put("runtime_binding",temporary.resolve("binding.json").toString());r.put("model","R");r.put("ld_format","eigen");r.put("ld_reference",temporary.resolve("ld").toString());r.put("gwas_summary",temporary.resolve("summary.ma").toString());r.put("original_gwas_summary",null);r.put("annotation_file",null);
        r.put("chain_length",3000);r.put("burnin",1000);r.put("thin",10);r.put("seed",20261202);r.put("threads",1);r.put("pi",null);r.put("gamma",null);r.put("unscale_genotype",false);r.put("robust",false);r.put("allow_original_restart",true);r.put("allow_source_exclusions",true);r.put("allow_original_numeric_coercions",false);r.put("chains",1);
        r.put("limits",Map.of("maximum_member_bytes",1_073_741_824L,"maximum_output_bytes",4_294_967_296L,"maximum_files",1000,"timeout_seconds",3600,"memory_bytes",4_294_967_296L,"maximum_snps",100000,"maximum_matrix_cells",1_000_000_000L,"maximum_sparse_records",100_000_000L,"maximum_line_characters",1048576));return r;
    }
    @Test void modelAndChainSettingsAreNeverSilentlyChanged()throws Exception {
        var r=request();assertEquals(3000,GctbWorkflowData.request(r).chain());
        r.put("model","RC");assertThrows(GctbWorkflowRuntime.Unavailable.class,()->GctbWorkflowData.request(r));r.put("model","R");r.put("ld_format","sparse");assertThrows(GctbWorkflowRuntime.Unavailable.class,()->GctbWorkflowData.request(r));
        r.put("ld_format","eigen");r.put("chains",2);assertThrows(GctbWorkflowRuntime.Unavailable.class,()->GctbWorkflowData.request(r));r.put("chains",1);r.put("chain_length",3001);assertThrows(IOException.class,()->GctbWorkflowData.request(r));
    }
    @Test void capturedWholeInputsCannotBeSilentlyMutated()throws Exception {
        var r=request();Path ld=temporary.resolve("ld");Files.createDirectory(ld);Files.writeString(ld.resolve("snp.info"),"original\n");Files.writeString(temporary.resolve("summary.ma"),"original\n");Path out=temporary.resolve("capture");Files.createDirectory(out);
        var parsed=GctbWorkflowData.request(r);GctbWorkflowData.capture(parsed,out);GctbWorkflowData.inputsUnchanged(out,parsed);Files.writeString(out.resolve("inputs/summary.ma"),"changed!\n");assertThrows(IOException.class,()->GctbWorkflowData.inputsUnchanged(out,parsed));assertEquals("original\n",Files.readString(temporary.resolve("summary.ma")));
    }
    @Test void errorsHaveProminentActionAndCannotOverwriteExistingOutput()throws Exception {
        Path out=temporary.resolve("export");var messages=new ByteArrayOutputStream();var stream=new PrintStream(messages,true,java.nio.charset.StandardCharsets.UTF_8);
        assertEquals(0,GctbToolsCli.run(new String[]{"--export-preparation",out.toString()},stream,stream));byte[] before=Files.readAllBytes(out.resolve("WARNINGS.md"));assertTrue(new String(before,java.nio.charset.StandardCharsets.UTF_8).contains("Original exit0 is insufficient"));
        assertEquals(2,GctbToolsCli.run(new String[]{"--export-preparation",out.toString()},stream,stream));assertArrayEquals(before,Files.readAllBytes(out.resolve("WARNINGS.md")));assertFalse(Files.exists(out.resolve("FAILURE.json")));
        Path req=temporary.resolve("request.json");var r=request();r.put("model","RC");NextflowFiles.writeJson(req,r);Path skip=temporary.resolve("skip");assertEquals(3,GctbToolsCli.run(new String[]{"--request",req.toString(),"--out",skip.toString()},stream,stream));assertTrue(Files.readString(skip.resolve("FAILURE.json")).contains("SKIP3"));assertFalse(Files.exists(skip.resolve("COMPLETED.json")));
    }
}
