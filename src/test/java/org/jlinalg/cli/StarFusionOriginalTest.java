package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StarFusionOriginalTest {
    @TempDir Path temp;
    private int run(String id,String... args) {
        var options=new ArrayList<>(List.of(args));options.addAll(List.of("--out",temp.resolve(id).toString()));
        try(var out=new PrintStream(OutputStream.nullOutputStream())) {return StarFusionOriginal.run(options.toArray(String[]::new),out,out);}
    }
    @Test void settingsAndRequiredInputs() throws Exception {
        var o=Map.of("genome-lib","ctat","left","reads","junctions","j","inspector","validate","denovo-reconstruct","true",
                     "min-ffpm","0.05","max-mate-distance","12500","no-annotation-filter","false");
        assertEquals(List.of("--denovo_reconstruct","--FusionInspector","validate","--STAR_max_mate_dist","12500","--min_FFPM","0.05"),StarFusionOriginal.settings(o));
        assertThrows(IOException.class,()->StarFusionOriginal.settings(Map.of("genome-lib","ctat","right","x")));
        assertThrows(IOException.class,()->StarFusionOriginal.settings(Map.of("genome-lib","ctat","left","x","denovo-reconstruct","true")));
        assertThrows(IOException.class,()->StarFusionOriginal.settings(Map.of("genome-lib","ctat","junctions","x","inspector","inspect")));
        assertThrows(IOException.class,()->StarFusionOriginal.settings(Map.of("genome-lib","ctat","left","x","min-ffpm","NaN")));
    }
    @Test void footerAndHeaderOnlyTable() throws Exception {
        Path f=temp.resolve("table");
        Files.writeString(f,"row\n# Nreads 5026\tNreadsUnique 1496\tNreadsMulti 285\n");assertEquals(5026,StarFusionOriginal.checkJunctions(f));
        Files.writeString(f,"row\n");assertThrows(IOException.class,()->StarFusionOriginal.checkJunctions(f));
        Files.writeString(f,"#FusionName\tJunctionReadCount\tSpanningFragCount\tFFPM\n");assertEquals(0,StarFusionOriginal.predictionRows(f));
        Files.writeString(f,"#FusionName\tJunctionReadCount\tSpanningFragCount\tFFPM\nA--B\t1\t0\n");assertThrows(IOException.class,()->StarFusionOriginal.predictionRows(f));
        var warnings=new ArrayList<String>();Files.writeString(f,"WARNING: detail\nSTAR-Fusion complete.\n");
        StarFusionOriginal.checkLog(f,0,warnings);assertFalse(warnings.isEmpty());
        Files.writeString(f,"STAR-Fusion complete.\nModuleNotFoundError: module\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->StarFusionOriginal.checkLog(f,1,warnings));
        Files.writeString(f,"Before running FusionInspector, you must set the environment variable TRINITY_HOME\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->StarFusionOriginal.checkLog(f,2,warnings));
    }
    @Test void missingAndInvalidInputs() throws Exception {
        assertEquals(3,run("prereq","--genome-lib",temp.resolve("absent").toString(),"--left","reads"));
        assertTrue(Files.readString(temp.resolve("prereq/WARNINGS.md")).contains("CTAT"));
        assertEquals(2,run("bad","--right","reads","--genome-lib","ctat"));
        assertFalse(Files.exists(temp.resolve("bad/summary.tsv")));
    }
    @Test void inspectorMustReportIndependentProductsOrExplicitEmptyInput() throws Exception {
        Path log=temp.resolve("caller.log");
        Files.writeString(log,"STAR-Fusion complete.\n");
        assertThrows(IOException.class,()->StarFusionOriginal.checkInspector("validate",temp,log,1));
        assertThrows(IOException.class,()->StarFusionOriginal.checkInspector("validate",temp,log,0));
        Files.writeString(log,"No fusions listed in input file: f.tsv, exiting gracefully.\n");
        assertEquals("no-input-candidates",StarFusionOriginal.checkInspector("validate",temp,log,0).status());
        assertThrows(IOException.class,()->StarFusionOriginal.checkInspector("validate",temp,log,1));
        Path dir=Files.createDirectory(temp.resolve("FusionInspector-validate"));
        for(String suffix:List.of(".tsv",".abridged.tsv"))
            Files.writeString(dir.resolve("finspector.FusionInspector.fusions"+suffix),"#FusionName\tJunctionReadCount\tSpanningFragCount\tFFPM\n");
        assertEquals(new StarFusionOriginal.Inspection("header-only","0"),StarFusionOriginal.checkInspector("validate",temp,log,1));
    }
}
