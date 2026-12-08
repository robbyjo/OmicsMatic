package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbisOriginalTest {
    @TempDir Path tmp;

    @Test void defaultsArePassedThroughAndIndependentModesHaveDistinctSwitches() {
        assertTrue(IbisOriginal.arguments(Map.of()).isEmpty());
        var actual=IbisOriginal.arguments(Map.of("ibd2","true","hbd","true","min-length2","2.5",
                "error-rate-hbd","0.008","min-markers","436","chromosome","22"));
        assertTrue(actual.containsAll(List.of("-2","-hbd","-mL2","2.5","-erH","0.008","-mt","436","-chr","22")));
        assertThrows(IllegalArgumentException.class,()->IbisOriginal.arguments(Map.of("min-markers2","40")));
        assertThrows(IllegalArgumentException.class,()->IbisOriginal.arguments(Map.of("binary","true","gzip","true")));
        assertThrows(IllegalArgumentException.class,()->IbisOriginal.arguments(Map.of("error-rate","1.1")));
    }

    @Test void dimensionsFailBeforeTheDetectorIsInvoked() throws Exception {
        Path input=panel(2);
        Files.write(Path.of(input+".bed"),new byte[]{0x6c,0x1b,1});
        assertEquals(2,run(input));
        assertTrue(Files.readString(tmp.resolve("output/WARNINGS.md")).contains("BED magic/size"));
        assertFalse(Files.exists(tmp.resolve("output/original")));
    }

    @Test void missingExecutableHasActionableSkipAndThirtyTwoSamplesAvoidLargePanelWarning() throws Exception {
        assertEquals(3,run(panel(32)));
        String warning=Files.readString(tmp.resolve("output/WARNINGS.md"));
        assertTrue(warning.contains("install IBIS 1.20.9"));
        assertFalse(warning.contains("33–64"));
    }

    @Test void thirtyThirdSampleTriggersSourceDefectWarningEvenWithIbd2Off() throws Exception {
        assertEquals(3,run(panel(33)));
        assertTrue(Files.readString(tmp.resolve("output/WARNINGS.md")).contains("at most 32"));
    }

    private int run(Path prefix) {
        var log=new PrintStream(new ByteArrayOutputStream());
        String[] args={"--bfile",prefix.toString(),"--out",tmp.resolve("output").toString(),
                "--executable",tmp.resolve("missing-executable").toString()};
        return IbisOriginal.run("original",args,log,log);
    }

    private Path panel(int n) throws Exception {
        Path input=tmp.resolve("array");
        var fam=new StringBuilder();
        for (int i=0;i<n;i++) fam.append("0 id").append(i).append(" 0 0 0 -9\n");
        Files.writeString(Path.of(input+".fam"),fam);
        Files.writeString(Path.of(input+".bim"),"1 rs1 0.5 1000 A G\n");
        byte[] bed=new byte[3+(n+3)/4];
        bed[0]=0x6c; bed[1]=0x1b; bed[2]=1;
        Files.write(Path.of(input+".bed"),bed);
        return input;
    }
}