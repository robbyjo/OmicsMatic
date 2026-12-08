package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HapNeOriginalTest {
    @TempDir Path tmp;

    @Test void fixedInferenceKeepsDiploidCountAndSourceDefaults() throws Exception {
        var config=HapNeOriginal.request(false,Map.of("histograms",tmp.toString(),"sample-size","36","mode","fixed","seed","180","u-min","0.03"));
        assertEquals(36,config.get("nb_samples"));
        assertEquals(100,config.get("nb_bootstraps"));
        assertEquals(0.03,config.get("u_min"));
        assertEquals("fixed",config.get("mode"));
        assertFalse(config.containsKey("filter_regions"));
        assertFalse(config.containsKey("yearly_rate_growth"));
    }

    @Test void reversedBoundsAndUnspecifiedCohortPreventModelOutput() {
        assertThrows(IllegalArgumentException.class,()->HapNeOriginal.request(false,Map.of("histograms",tmp.toString())));
        assertThrows(IllegalArgumentException.class,()->HapNeOriginal.request(false,Map.of("histograms",tmp.toString(),"sample-size","8","u-min",".05","u-max",".03")));
    }

    @Test void missingInterpreterCreatesARecoverableSkip() throws Exception {
        var opt=HapNeOriginal.request(true,Map.of("segments",tmp.toString()));
        assertEquals("fail",opt.get("missing_regions"));
        assertEquals(8,opt.get("cm_column"));
        Path out=tmp.resolve("result");
        String[] args={"--python",tmp.resolve("missing-python").toString(),"--segments",tmp.toString(),"--out",out.toString()};
        var err=new ByteArrayOutputStream();
        assertEquals(3,HapNeOriginal.run("original-hist",args,System.out,new PrintStream(err)));
        assertFalse(Files.exists(out.resolve("original")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--python"));
        assertTrue(Files.isDirectory(out.resolve("diagnostics")));
        assertEquals(2,HapNeOriginal.run("original-hist",args,System.out,new PrintStream(err)));
    }
}
