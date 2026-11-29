package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class CellTypistWorkflowTest {
    @TempDir Path temp;
    @SuppressWarnings("unchecked") private Map<String,Object> example()throws Exception{return new LinkedHashMap<>((Map<String,Object>)SimpleJson.parse(utf8(CellTypistRuntime.resource("request-example.json"))));}
    @Test void requestCannotConfuseTrainingAndSuppliedModel()throws Exception {
        var d=example();CellTypistRequest.validate(d);d.put("model_pickle","/some/model.pkl");assertThrows(IOException.class,()->CellTypistRequest.validate(d));
        d.put("operation","ANNOTATE");d.put("train_h5ad","");d.put("training",Map.of());CellTypistRequest.validate(d);
    }
    @Test void unknownSettingsAndIntegerOverflowCannotSilentlyChangeExecution()throws Exception {
        var d=example();d.put("gpu",true);var unknown=d;assertThrows(IOException.class,()->CellTypistRequest.validate(unknown));
        d=example();var limits=new LinkedHashMap<Object,Object>((Map<?,?>)d.get("process_limits"));limits.put("open_files",4294968320L);d.put("process_limits",limits);var invalid=d;assertThrows(ArithmeticException.class,()->CellTypistRequest.validate(invalid));
    }
    @Test void missingModelEditionIsSkippedRatherThanInferred()throws Exception {
        var d=example();d.put("edition","latest");assertThrows(NextflowProcess.Unavailable.class,()->CellTypistRequest.validate(d));
    }
    @Test void binaryReaderChecksWholeShapeHashAndFiniteValues()throws Exception {
        Path p=temp.resolve("matrix.f64");Files.write(p,ByteBuffer.allocate(16).order(ByteOrder.LITTLE_ENDIAN).putDouble(1).putDouble(2).array());
        var original=pin(p,16,()->{});var d=Map.of("shape",List.of(1,2),"storage","IEEE754_FLOAT64_LE","identity",Map.of("bytes",original.bytes(),"sha256",original.sha256()));assertArrayEquals(new double[]{1,2},CellTypistAudit.data(p,d,16,()->{},1,2));
        assertThrows(IOException.class,()->CellTypistAudit.data(p,d,16,()->{},2,1));Files.write(p,new byte[16]);assertThrows(IOException.class,()->CellTypistAudit.data(p,d,16,()->{},1,2));
        Files.write(p,ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putDouble(Double.NaN).array());var invalid=pin(p,8,()->{});var nonfinite=Map.of("shape",List.of(1),"storage","IEEE754_FLOAT64_LE","identity",Map.of("bytes",invalid.bytes(),"sha256",invalid.sha256()));assertThrows(IOException.class,()->CellTypistAudit.data(p,nonfinite,8,()->{},1));
    }
    @Test void setupExportsExactAssetsWithoutAnAnalysis()throws Exception {
        Path out=temp.resolve("setup");var stdout=new ByteArrayOutputStream();var stderr=new ByteArrayOutputStream();assertEquals(0,CellTypistToolsCli.run(new String[]{"--export-setup",out.toString()},new PrintStream(stdout),new PrintStream(stderr)),stderr.toString());
        assertArrayEquals(CellTypistRuntime.resource("workflow.py"),Files.readAllBytes(out.resolve("workflow.py")));assertFalse(Files.exists(out.resolve("bundle")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No installation or analysis"));
        assertEquals(2,CellTypistToolsCli.run(new String[]{"--export-setup",out.toString()},new PrintStream(stdout),new PrintStream(stderr)));assertFalse(Files.exists(out.resolve("FAILURE.json")));
    }
    @Test void evidenceInventoryRejectsAddedOrChangedScientificFiles()throws Exception {
        Files.writeString(temp.resolve("source.txt"),"original");var original=CellTypistToolsCli.inventory(temp,()->{});Files.writeString(temp.resolve("source.txt"),"changed");assertNotEquals(original,CellTypistToolsCli.inventory(temp,()->{}));
        Files.writeString(temp.resolve("added.txt"),"extra");assertEquals(2,CellTypistToolsCli.inventory(temp,()->{}).size());
    }
}
