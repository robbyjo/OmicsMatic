package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class MungeSumstatsWorkflowTest {
    @TempDir Path temporary;
    Map<Object,Object> request()throws IOException {
        return new LinkedHashMap<>(object(NextflowParameters.parse(new String(MungeSumstatsRuntime.resource("request-example.json"),java.nio.charset.StandardCharsets.UTF_8),4_194_304,100_000)));
    }
    @Test void explicitOriginalProfileAndSettingsValidate()throws Exception {
        var d=request();MungeSumstatsRequest.validate(d);d.put("dbSNP",144);d.put("convert_ref_genome","GRCh38");MungeSumstatsRequest.validate(d);
    }
    @Test void unknownEditionsAndReferenceChoicesAreNeverSubstituted()throws Exception {
        var d=request();d.put("edition","1.20.1");assertThrows(NextflowProcess.Unavailable.class,()->MungeSumstatsRequest.validate(d));
        d.put("edition","1.10.1");d.put("dbSNP",156);assertThrows(IOException.class,()->MungeSumstatsRequest.validate(d));
        d.put("dbSNP",155);d.put("ref_genome",null);assertThrows(IOException.class,()->MungeSumstatsRequest.validate(d));
    }
    @Test void unknownMappingOrOutputArgumentsSkipRatherThanChangeRequest()throws Exception {
        var d=request();d.put("format_arguments",Map.of("mapping_file","other.tsv"));assertThrows(NextflowProcess.Unavailable.class,()->MungeSumstatsRequest.validate(d));
        d.put("format_arguments",Map.of("save_format","LDSC"));assertThrows(NextflowProcess.Unavailable.class,()->MungeSumstatsRequest.validate(d));
    }
    void field(Path root,String name,double[] values,Map<String,Object> fields)throws IOException {
        ByteBuffer b=ByteBuffer.allocate(values.length*8).order(ByteOrder.LITTLE_ENDIAN);for(double v:values)b.putDouble(v);Path file=root.resolve(name+".f64");Files.write(file,b.array());fields.put(name,Map.of("file",name+".f64","identity",pin(file,10000,()->{})));
    }
    Path capture(boolean bad)throws IOException {
        Path bundle=temporary.resolve("bundle");Path root=bundle.resolve("source/native-output");Files.createDirectories(root);var fields=new TreeMap<String,Object>();
        field(root,"BETA",new double[]{.5,-.7},fields);field(root,"SE",new double[]{.25,.1},fields);field(root,"Z",new double[]{2,bad?-6:-7},fields);
        writeJson(root.resolve("metadata.json"),Map.of("rows",2,"original_columns",List.of("SNP","BETA","SE","Z"),"fields",fields,"z_relationship_mode","BETA","storage","FINITE_FLOAT64_LE"));return bundle;
    }
    @Test void completeNativeSignedZAuditUsesEveryOutputRow()throws Exception {
        var d=request();d.put("format_arguments",Map.of("compute_z","BETA","force_new_z",true));var value=MungeSumstatsAudit.run(capture(false),d,()->{});assertEquals(2L,value.get("signed_z_relationship_rows"));assertEquals(6L,value.get("checked_finite_numeric_values"));
    }
    @Test void wrongFiniteStatisticAndWholePopulationCapacityRefuse()throws Exception {
        var d=request();d.put("format_arguments",Map.of("compute_z","BETA","force_new_z",true));Path bundle=capture(true);assertThrows(IOException.class,()->MungeSumstatsAudit.run(bundle,d,()->{}));
        d.put("maximum_numeric_bytes",8);assertThrows(IOException.class,()->MungeSumstatsAudit.run(bundle,d,()->{}));
    }
    @Test void changedCapturedBytesAreDetectedBeforeNumericalComparison()throws Exception {
        var d=request();d.put("format_arguments",Map.of("compute_z","BETA","force_new_z",true));Path bundle=capture(false);Files.write(bundle.resolve("source/native-output/Z.f64"),new byte[16]);assertThrows(IOException.class,()->MungeSumstatsAudit.run(bundle,d,()->{}));
    }
    @Test void helpAndSetupMakeFailureRecoveryVisible()throws Exception {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();assertEquals(0,MungeSumstatsToolsCli.run(new String[]{"--help"},new PrintStream(out),new PrintStream(err)));assertTrue(out.toString().contains("SKIP3/exit3"));assertTrue(MungeSumstatsToolsCli.ACTION.contains("whole inputs"));
    }
    @Test void prematureParserWarningRejectsOtherwiseSuccessfulSourceCompletion()throws Exception {
        var d=request();
        for(boolean premature:new boolean[]{false,true}){
            Path bundle=temporary.resolve(premature?"partial-source":"complete-source");Files.createDirectories(bundle.resolve("source"));
            writeJson(bundle.resolve("source/COMPLETED.json"),Map.of("status","PASS_COMPLETE_ORIGINAL_MUNGESUMSTATS_FORMAT","edition","1.10.1","whole_original_input_captured",true,"source_namespace_unchanged",true));
            writeJson(bundle.resolve("source/diagnostics.json"),Map.of("warnings",List.of(premature?"Stopped early on line 408. Expected 12 fields but found 10.":"Original reference-package import warning")));
            if(premature)assertTrue(assertThrows(IOException.class,()->MungeSumstatsToolsCli.sourceScope(bundle,d)).getMessage().contains("parser stopped"));
            else assertDoesNotThrow(()->MungeSumstatsToolsCli.sourceScope(bundle,d));
        }
    }
}
