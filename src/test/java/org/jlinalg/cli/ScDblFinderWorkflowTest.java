package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class ScDblFinderWorkflowTest {
    @TempDir Path temporary;
    Map<Object,Object> request()throws IOException {
        return new LinkedHashMap<>(object(NextflowParameters.parse(new String(ScDblFinderRuntime.resource("request-example.json"),java.nio.charset.StandardCharsets.UTF_8),4_194_304,100_000)));
    }
    void field(Path root,String name,double[] values,Map<String,Object> fields)throws IOException {
        var b=ByteBuffer.allocate(values.length*8).order(ByteOrder.LITTLE_ENDIAN);for(double v:values)b.putDouble(v);
        Path p=root.resolve(name+".f64");Files.write(p,b.array());fields.put(name,Map.of("file",name+".f64","identity",pin(p,10000,()->{})));
    }
    Path capture(String kind)throws IOException {
        Path bundle=temporary.resolve(kind);Path root=bundle.resolve("source/native-output");Files.createDirectories(root);var fields=new TreeMap<String,Object>();
        field(root,"score",new double[]{.5,.7,.9},fields);
        field(root,"class_doublet",new double[]{kind.equals("wrong-class")?1:0,1,1},fields);
        field(root,"is_real",new double[]{1,1,0},fields);
        field(root,"threshold",new double[]{.5,.5,.5},fields);
        field(root,"original_row",new double[]{1,kind.equals("wrong-mapping")?1:2},fields);
        var group=Map.of("label","all","rows",kind.equals("wrong-group")?List.of(1,2,2):List.of(1,2,3),"threshold",.5,"observed_cells",2,"diagnostics",Map.of("FNR",0.0,"FDR",2.0/3,"FPR",1.0));
        var md=new LinkedHashMap<String,Object>();md.put("schema_version",1);md.put("storage","FINITE_FLOAT64_LE");md.put("rows",3);md.put("observed_cells",2);md.put("row_ids",List.of("a,b","b","artificial0"));md.put("original_cell_ids",List.of("a,b","b"));md.put("fields",fields);md.put("groups",List.of(group));md.put("cluster_groups",List.of());md.put("sample_observed_counts",List.of(2));md.put("global_rate",kind.equals("wrong-rate")?.008:.000016);md.put("rate_per_thousand",.008);md.put("original_classifier_comparison","score > threshold");md.put("diagnostic_comparison","score >= threshold");md.put("independent_raw_RDS_or_classifier_reconstruction",false);
        md.put("source_row_identity","ORIGINAL_SAMPLE_GROUP_AND_MODEL_ROW_ORDINAL");writeJson(root.resolve("metadata.json"),md);return bundle;
    }
    @Test void explicitDefaultProfileAndColumnChoicesValidate()throws Exception {
        var d=request();ScDblFinderRequest.validate(d);d.put("clusters","original_clusters");d.put("samples","capture");ScDblFinderRequest.validate(d);d.put("clusters",true);ScDblFinderRequest.validate(d);
    }
    @Test void unqualifiedEditionCallbackAndClassifierModesSkip()throws Exception {
        var d=request();d.put("edition","1.28.0");assertThrows(NextflowProcess.Unavailable.class,()->ScDblFinderRequest.validate(d));
        d.put("edition","1.23.4");d.put("scdblfinder_arguments",Map.of("score","weighted"));assertThrows(NextflowProcess.Unavailable.class,()->ScDblFinderRequest.validate(d));
        d.put("scdblfinder_arguments",Map.of("processing","rawFeatures"));assertThrows(NextflowProcess.Unavailable.class,()->ScDblFinderRequest.validate(d));
        d.put("scdblfinder_arguments",Map.of("knownDoublets","truth"));assertThrows(NextflowProcess.Unavailable.class,()->ScDblFinderRequest.validate(d));
    }
    @Test void incompleteVectorsAndAmbiguousScoreCriteriaAreRefused()throws Exception {
        var d=request();d.put("scdblfinder_arguments",Map.of("k",Arrays.asList(3,null,25)));assertThrows(IOException.class,()->ScDblFinderRequest.validate(d));
        d.put("scdblfinder_arguments",Map.of());d.put("score_criterion",Map.of("mode","NONE","threshold",.5));assertThrows(IOException.class,()->ScDblFinderRequest.validate(d));
        d.put("score_criterion",Map.of("mode","KEEP_BELOW","threshold",2));assertThrows(IOException.class,()->ScDblFinderRequest.validate(d));
    }
    @Test void originalClassifierAndInclusiveDiagnosticsKeepDifferentBoundaries()throws Exception {
        var d=request();d.put("score_criterion",Map.of("mode","EXCLUDE_ABOVE","threshold",.5));var a=ScDblFinderAudit.run(capture("valid"),d,()->{});
        assertEquals(2,a.summary().get("observed_cells"));assertEquals(3,a.summary().get("all_model_rows"));assertEquals(1L,a.summary().get("original_doublet_calls"));assertArrayEquals(new boolean[]{false,true},a.calls());assertArrayEquals(new boolean[]{true,false},a.explicitKeep());
        Path csv=temporary.resolve("cells.csv");ScDblFinderAudit.writeCells(csv,a);assertTrue(Files.readString(csv).contains("\"a,b\",0.5,singlet,true\n"));
    }
    @Test void noDeclaredCriterionMakesNoImplicitCellSelection()throws Exception {
        var a=ScDblFinderAudit.run(capture("no-rule"),request(),()->{});assertNull(a.explicitKeep());assertEquals(false,a.summary().get("criterion_requested"));
        Path csv=temporary.resolve("no-rule.csv");ScDblFinderAudit.writeCells(csv,a);assertTrue(Files.readString(csv).contains(",not_requested\n"));
    }
    @Test void internallyResealedWrongFiniteClassStillFailsNativeArithmetic()throws Exception {
        assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("wrong-class"),request(),()->{}));
    }
    @Test void groupCoverageAndOriginalCellMappingsMustBeComplete()throws Exception {
        assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("wrong-group"),request(),()->{}));
        assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("wrong-mapping"),request(),()->{}));
    }
    @Test void changedNumericBytesAndWholeOutputCapacityFailWithoutPrefixes()throws Exception {
        var d=request();Path p=capture("changed-bytes");Files.write(p.resolve("source/native-output/score.f64"),new byte[24]);assertThrows(IOException.class,()->ScDblFinderAudit.run(p,d,()->{}));
        var capped=request();capped.put("maximum_numeric_bytes",8);assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("capacity"),capped,()->{}));
    }
    @Test void wrongRateAndMissingRequestedClusterDiagnosticsAreRefused()throws Exception {
        assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("wrong-rate"),request(),()->{}));
        var d=request();d.put("clusters",true);assertThrows(IOException.class,()->ScDblFinderAudit.run(capture("missing-clusters"),d,()->{}));
    }
    @Test void setupExportKeepsRecoveryAndLicenseProminent()throws Exception {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();assertEquals(0,ScDblFinderToolsCli.run(new String[]{"--help"},new PrintStream(out),new PrintStream(err)));assertTrue(out.toString().contains("SKIP3/exit3"));
        Path exported=temporary.resolve("setup");assertEquals(0,ScDblFinderToolsCli.run(new String[]{"--export-setup",exported.toString()},new PrintStream(out),new PrintStream(err)));assertTrue(Files.readString(exported.resolve("WARNINGS.md")).contains("no complete requested result"));assertTrue(Files.readString(exported.resolve("LICENSE-GPL-3.0.txt")).contains("GNU GENERAL PUBLIC LICENSE"));
    }
    Path multipleSamples(boolean duplicateWithinSample)throws IOException {
        Path bundle=temporary.resolve(duplicateWithinSample?"bad-within-sample":"valid-reused-artificial");Path root=bundle.resolve("source/native-output");Files.createDirectories(root);var fields=new TreeMap<String,Object>();
        field(root,"score",new double[]{.5,.7,.9,.6,.7,.9},fields);field(root,"class_doublet",new double[]{0,1,1,1,1,1},fields);field(root,"is_real",new double[]{1,0,0,1,0,0},fields);field(root,"threshold",new double[]{.5,.5,.5,.5,.5,.5},fields);field(root,"original_row",new double[]{1,4},fields);
        var md=new LinkedHashMap<String,Object>();md.put("schema_version",1);md.put("storage","FINITE_FLOAT64_LE");md.put("rows",6);md.put("observed_cells",2);md.put("row_ids",List.of("a,b","ADbl_1",duplicateWithinSample?"ADbl_1":"ADbl_2","b","ADbl_1","ADbl_2"));md.put("original_cell_ids",List.of("a,b","b"));md.put("fields",fields);md.put("source_row_identity","ORIGINAL_SAMPLE_GROUP_AND_MODEL_ROW_ORDINAL");
        var diagnostics=Map.of("FNR",0.0,"FDR",1.0/3,"FPR",1.0);md.put("groups",List.of(Map.of("label","A","rows",List.of(1,2,3),"threshold",.5,"observed_cells",1,"diagnostics",diagnostics),Map.of("label","B","rows",List.of(4,5,6),"threshold",.5,"observed_cells",1,"diagnostics",diagnostics)));md.put("cluster_groups",List.of());md.put("sample_observed_counts",List.of(1,1));md.put("global_rate",.000008);md.put("rate_per_thousand",.008);md.put("original_classifier_comparison","score > threshold");md.put("diagnostic_comparison","score >= threshold");md.put("independent_raw_RDS_or_classifier_reconstruction",false);writeJson(root.resolve("metadata.json"),md);return bundle;
    }
    @Test void originalArtificialNamesRemainUnchangedAcrossDistinctSamples()throws Exception {
        var a=ScDblFinderAudit.run(multipleSamples(false),request(),()->{});assertEquals(2,a.summary().get("source_groups"));assertEquals(6,a.summary().get("all_model_rows"));assertEquals(List.of("a,b","b"),a.ids());assertThrows(IOException.class,()->ScDblFinderAudit.run(multipleSamples(true),request(),()->{}));
    }
}
