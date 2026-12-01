package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Structural/refusal cases; these fixtures do not claim original R execution. */
class ScranAuditTest {
    @TempDir Path temporary;
    @SuppressWarnings("unchecked") Map<String,Object> request()throws Exception {return (Map<String,Object>)SimpleJson.parse(utf8(ScranRuntime.resource("request-example.json")));}
    Path root()throws Exception {return Files.createDirectories(temporary.resolve("source/native-output"));}
    static void ids(Path path,String... values)throws Exception {
        try(var out=new DataOutputStream(Files.newOutputStream(path))) {
            out.writeInt(Integer.reverseBytes(values.length));
            for(String value:values){byte[] raw=value.getBytes(StandardCharsets.UTF_8);out.writeInt(Integer.reverseBytes(raw.length));out.write(raw);}
        }
    }
    static void numbers(Path path,int rows,double[]... columns)throws Exception {
        try(var out=new DataOutputStream(Files.newOutputStream(path))) {
            out.writeInt(Integer.reverseBytes(rows));out.writeInt(Integer.reverseBytes(columns.length));
            for(double[] column:columns)for(double value:column)out.writeLong(Long.reverseBytes(Double.doubleToRawLongBits(value)));
        }
    }
    void variance()throws Exception {
        Path out=root();ids(out.resolve("feature-ids.bin"),"g1","g2");ids(out.resolve("cell-ids.bin"),"c1","c2","c3");ids(out.resolve("variance-ids.bin"),"g1","g2");
        numbers(out.resolve("variance.f64"),2,new double[]{4,3},new double[]{.05,.051},new double[]{5,7},new double[]{1,4});
        try(var stream=new DataOutputStream(Files.newOutputStream(out.resolve("hvg-indices.i32")))){stream.writeInt(Integer.reverseBytes(1));stream.writeInt(0);}
        writeJson(out.resolve("manifest.json"),Map.of("schema_version",1,"operation","VARIANCE_HVG","features",2,"cells",3,"tables",List.of(Map.of("name","variance","rows",2,"columns",List.of("bio","FDR","total","tech"),"row_ids","variance-ids.bin","numeric","variance.f64")),"full_original_result_retained",true,"no_external_cell_or_feature_subset",true,"graph",new LinkedHashMap<>()));
        var map=new LinkedHashMap<Object,Object>(object(json(out.resolve("manifest.json"),1_000_000)));map.put("graph",null);Files.delete(out.resolve("manifest.json"));writeJson(out.resolve("manifest.json"),map);
    }
    @Test void completeVarianceRowsAndEveryNativeHvgIndexAreChecked()throws Exception {
        variance();var audit=ScranAudit.run(temporary,request(),()->{});
        assertEquals(2,audit.get("features"));assertEquals(1,audit.get("native_HVG_indices_compared"));assertEquals(2L,audit.get("variance_decomposition_relations_checked"));
    }
    @Test void originalHvgMembershipCannotBeChangedWhileKeepingTheSameCount()throws Exception {
        variance();try(var stream=new DataOutputStream(Files.newOutputStream(root().resolve("hvg-indices.i32")))){stream.writeInt(Integer.reverseBytes(1));stream.writeInt(Integer.reverseBytes(1));}
        assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
    }
    @Test void extendedNumericPayloadIsNotAdmittedAsAValidPrefix()throws Exception {
        variance();Files.write(root().resolve("variance.f64"),new byte[]{0},StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
    }
    @Test void originalMissingValuesRemainMissingAndAreCounted()throws Exception {
        variance();numbers(root().resolve("variance.f64"),2,new double[]{4,3},new double[]{.05,Double.NaN},new double[]{5,7},new double[]{1,4});
        assertEquals(1L,ScranAudit.run(temporary,request(),()->{}).get("original_missing_numeric_values_retained"));
    }
    @Test void infiniteResultsAndOutOfRangeProbabilitiesAreRefused()throws Exception {
        variance();numbers(root().resolve("variance.f64"),2,new double[]{4,Double.POSITIVE_INFINITY},new double[]{.05,.1},new double[]{5,7},new double[]{1,4});
        assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
        numbers(root().resolve("variance.f64"),2,new double[]{4,3},new double[]{.05,1.1},new double[]{5,7},new double[]{1,4});
        assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
    }
    @Test void aDuplicateIdentifierCannotHideALostOriginalFeature()throws Exception {
        variance();ids(root().resolve("variance-ids.bin"),"g1","g1");assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
    }
    @Test void anInconsistentBiologicalVarianceIsRefused()throws Exception {
        variance();numbers(root().resolve("variance.f64"),2,new double[]{4,8},new double[]{.05,.1},new double[]{5,7},new double[]{1,4});
        assertThrows(IOException.class,()->ScranAudit.run(temporary,request(),()->{}));
    }
    @Test void totalResultCapacityDoesNotAdmitATablePrefix()throws Exception {
        variance();var d=request();d.put("maximum_numeric_bytes",32);assertThrows(IOException.class,()->ScranAudit.run(temporary,d,()->{}));
    }
    @Test void cancellationIsObservedDuringCompleteReads()throws Exception {
        variance();assertThrows(java.util.concurrent.CancellationException.class,()->ScranAudit.run(temporary,request(),()->{throw new java.util.concurrent.CancellationException();}));
    }
}
