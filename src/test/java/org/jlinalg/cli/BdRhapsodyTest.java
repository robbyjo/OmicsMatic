/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BdRhapsodyTest {
    @TempDir Path dir;
    private static final String COUNTS="Cell_Index,A,mt-X\nx,240,60\ny,301,0\nz,3,1\nw,1,0\nv,0,0\n";
    private static final String TAGS="Cell_Index,Sample_Tag,Sample_Name\n"
            +"v,SampleTag01_mm,One\nw,Undetermined,Undetermined\ny,SampleTag01_mm,One\n"
            +"x,SampleTag01_mm,One\nz,Multiplet,Multiplet\n";

    private Path run(String matrix,String labels,int code,String status,String... args) throws IOException {
        Path out=dir.resolve("results");
        Path data=dir.resolve("data.csv"),tags=dir.resolve("tags.csv");
        if (matrix!=null) Files.writeString(data,matrix);
        if (labels!=null) Files.writeString(tags,labels);
        var options=new ArrayList<>(List.of("summarize","--matrix",data.toString(),"--species","mouse",
                "--calls",tags.toString(),"--out",out.toString()));
        options.addAll(Arrays.asList(args));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(code,BdRhapsodyCli.run(options.toArray(String[]::new),log,log),bytes::toString);
        }
        if (status!=null) {
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"status\":\""+status+"\""));
            String notice=Files.readString(out.resolve("WARNINGS.md"));
            String marker=code==3?"SKIP3":code==2?"FAIL2":status.equals("NO_RESULT")?status:"WARNING.";
            assertTrue(notice.contains(marker) && bytes.toString().contains(marker),notice);
        } else assertTrue(bytes.toString().contains("FAIL2"));
        if (code!=0) for (String file:List.of("run","cells.tsv","metrics.tsv","summary.tsv","groups","retained","tag-model.tsv"))
            assertFalse(Files.exists(out.resolve(file)),file);
        return out;
    }

    @Test void pooledMetricsAndExactBoundaries() throws IOException {
        var out=run(COUNTS,TAGS,0,"completed","--qc","p051-molecules","--split");
        var cells=Files.readAllLines(out.resolve("cells.tsv"));
        assertEquals("x\tSampleTag01_mm\tOne\t300\t2\t60\t20.0\tkeep",cells.get(1));
        assertTrue(cells.get(2).endsWith("\tover_300_molecules"));
        assertTrue(cells.get(3).endsWith("\tover_20_percent_mt"));
        assertTrue(cells.get(4).endsWith("\tkeep"));
        assertTrue(cells.get(5).endsWith("\tNA\tempty"));
        assertEquals("All_Cells\t5\t606\t121.2\t4.0\t1.2\t1.0\t2",
                Files.readAllLines(out.resolve("metrics.tsv")).get(1));
        assertEquals(List.of("x"),Files.readAllLines(out.resolve("groups/SampleTag01_mm/barcodes.tsv")));
        assertEquals(List.of("w"),Files.readAllLines(out.resolve("groups/Multiplet_and_Undetermined/barcodes.tsv")));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("output_rows\t2\n"));
    }

    @Test void featuresAndMoleculesDiffer() throws IOException {
        var out=run(COUNTS,TAGS,0,"completed","--qc","p051-features","--exclude-multiplets");
        assertEquals(List.of("x","y","w"),Files.readAllLines(out.resolve("retained/barcodes.tsv")));
        assertTrue(Files.readAllLines(out.resolve("cells.tsv")).get(3).endsWith("\tmultiplet"));
    }

    @Test void aboveFeatureThreshold() throws IOException {
        StringBuilder h=new StringBuilder("Cell_Index,mt-X");
        for (int i=0;i<300;i++) h.append(",A").append(i);
        var out=run(h+"\nx"+",1".repeat(301)+"\ny,0"+",1".repeat(300)+"\n",
                "Cell_Index,Sample_Tag,Sample_Name\nx,SampleTag01_mm,a\ny,SampleTag01_mm,a\n",0,"completed","--qc","p051-features");
        assertTrue(Files.readAllLines(out.resolve("cells.tsv")).get(1).endsWith("\tover_300_features"));
        assertEquals(List.of("y"),Files.readAllLines(out.resolve("retained/barcodes.tsv")));
    }

    @Test void emptyResultHasNoSplitMatrices() throws IOException {
        var out=run(COUNTS.replace("240,60","241,60").replace("w,1,0","w,0,0"),TAGS,0,
                "NO_RESULT","--qc","p051-molecules","--split");
        assertFalse(Files.exists(out.resolve("groups")));
        assertTrue(Files.isRegularFile(out.resolve("cells.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"repeat","conflict","species","absent","extra","unknown","path","blank","header"})
    void refusesInvalidTagSet(String issue) throws IOException {
        String edited=switch (issue) {
            case "repeat" -> TAGS+"x,SampleTag01_mm,One\n";
            case "conflict" -> TAGS.replace("x,SampleTag01_mm,One","x,SampleTag01_mm,Other");
            case "species" -> TAGS.replace("_mm","_hs");
            case "absent" -> TAGS.replace("z,Multiplet,Multiplet\n","");
            case "extra" -> TAGS+"z2,Multiplet,Multiplet\n";
            case "unknown" -> TAGS.replace("y,","q,");
            case "path" -> TAGS.replace("SampleTag01_mm","../invalid");
            case "blank" -> TAGS.replace("One","");
            default -> TAGS.replace("Sample_Tag","foo");
        };
        run(COUNTS,edited,2,"failed","--split");
    }

    @Test void noMitochondrialAnnotationIsNotZeroPercentForFiltering() throws IOException {
        run(COUNTS.replace("mt-X","X"),TAGS,2,"failed","--qc","p051-molecules");
    }
    @Test void missingMitochondrialPanelGivesUndefinedFraction() throws IOException {
        var out=run(COUNTS.replace("mt-X","X"),TAGS,0,"completed");
        assertTrue(Files.readAllLines(out.resolve("cells.tsv")).get(1).endsWith("\tNA\tkeep"));
    }

    @Test void missingTagFileSkips() throws IOException { run(COUNTS,null,3,"skipped"); }
    @Test void missingMatrixSkips() throws IOException { run(null,TAGS,3,"skipped"); }
    @Test void invalidProfileFails() throws IOException { run(COUNTS,TAGS,2,null,"--qc","reverse"); }
}
