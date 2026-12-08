package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CiriOriginalTest {
    @TempDir Path dir;
    @Test void originalOptionsForwardOnlyTheirSourceForms() {
        assertEquals(List.of("-low","-U","20","-S","10000","-E","0.1"),CiriOriginal.settings(true,Map.of("stringency","low","min-mapq","20","max-span","10000","min-ratio","0.1")));
        assertEquals(List.of("-p","case1","-a","7","-l","2","--no-fsj"),CiriOriginal.settings(false,Map.of("prefix","case1","anchor","7","library-type","2","no-fsj","true")));
        assertThrows(IllegalArgumentException.class,()->CiriOriginal.settings(false,Map.of("prefix","../escape")));
        assertThrows(IllegalArgumentException.class,()->CiriOriginal.settings(true,Map.of("min-ratio","NaN")));
    }
    @Test void originalJunctionCoordinatesAndReleaseMetadata() throws Exception {
        Path bed=dir.resolve("input.bed");
        Files.writeString(bed,"chr1\t1\t201\tchr1:1|201\t.\t+\n");CiriOriginal.validateBed(bed);
        Files.writeString(bed,"chr1\t0\t201\tchr1:0|201\t.\t+\n");assertThrows(IOException.class,()->CiriOriginal.validateBed(bed));
        Path gtf=dir.resolve("data.gtf");String header="##Total_Reads: 40\n##Mapped_Reads: 30\n##Circular_Reads: 4\n##version: 1.1.3\n";
        Files.writeString(gtf,header);assertEquals(0,CiriOriginal.quantRows(gtf));
        Files.writeString(gtf,header+"chr1\tCIRIquant\tcircRNA\t1\t201\t55\t+\t.\tcirc_id \"chr1:1|201\"; bsj 2.000; fsj 1.000; junc_ratio 0.800;\n");assertEquals(1,CiriOriginal.quantRows(gtf));
        Files.writeString(gtf,header.replace("1.1.3","0.2.0"));assertThrows(IOException.class,()->CiriOriginal.quantRows(gtf));
    }
    @Test void zeroExitRequiresTheGenuineEndMarker() throws Exception {
        Path log=dir.resolve("caller");
        Files.writeString(log,"partial data\n");assertThrows(IOException.class,()->CiriOriginal.checkLog(log,0,true,new ArrayList<>()));
        Files.writeString(log,"Warning: synthetic diagnostic\nCIRI finished its work.\n");var warnings=new ArrayList<String>();CiriOriginal.checkLog(log,0,true,warnings);assertEquals(1,warnings.size());
        Files.writeString(log,"ImportError: missing private runtime dependency\n");assertThrows(VariantScoreAnalysis.Unavailable.class,()->CiriOriginal.checkLog(log,1,false,new ArrayList<>()));
    }
    @Test void callerYamlReachesOriginalCommandThroughGlobalParser() throws Exception {
        Path yaml=dir.resolve("reference.yml"), out=dir.resolve("missing-quantifier");
        Files.writeString(yaml,"name: biological-reference\nreference: {}\n");
        try(var mute=new PrintStream(OutputStream.nullOutputStream())){
            assertEquals(3,JLinAlgCli.run(new String[]{"ciri","quantify-original","--reference-config",yaml.toString(),
                "--ciriquant",dir.resolve("absent-ciriquant").toString(),"--out",out.toString(),"--no-config"},mute,mute));
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
    }
    @Test void missingCallerProducesRecoverableSkip() throws Exception {
        Path out=dir.resolve("result");
        try(var mute=new PrintStream(OutputStream.nullOutputStream())){
            assertEquals(3,CiriOriginal.run("detect-original",new String[]{"--out",out.toString(),"--ciri2",dir.resolve("absent.pl").toString()},mute,mute));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));assertFalse(Files.exists(out.resolve("summary.tsv")));
    }
    @Test void unsupportedPlatformIsActionable() throws Exception {
        assertDoesNotThrow(()->CiriOriginal.requireSupportedHost("Linux"));
        assertTrue(assertThrows(VariantScoreAnalysis.Unavailable.class,()->CiriOriginal.requireSupportedHost("Windows 11")).getMessage().contains("existing Linux host"));
    }
    @Test void taggedQuantifierDerivesItsIndexBuilderFromAlignerPath() throws Exception {
        Path aligner=dir.resolve("hisat2");Files.writeString(aligner,"executable");
        var missing=assertThrows(VariantScoreAnalysis.Unavailable.class,()->CiriOriginal.linkBuilder(dir,aligner));
        assertTrue(missing.getMessage().contains("hisat2-build"));
    }
}
