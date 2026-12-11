/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HarmonyImagingExportTest {
    @TempDir Path dir;
    private int run(Path input,String name,String... extra) {
        var args=new ArrayList<>(List.of("--input",input.toString(),"--out",dir.resolve(name).toString()));
        args.addAll(List.of(extra));
        return HarmonyImagingExport.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void sourceObjectGroupsAndInclusiveFraction() throws Exception {
        String text="Database Name\tODA\tColumn2\nPopulation\tCells\n[Data]\n"
                +"Row\tColumn\tPlane\tTimepoint\tField\tObject No\tKi67 puncta\t\n"
                +"1\t2\t1\t0\t3\t1\t0\t\n1\t2\t1\t0\t3\t2\t2\t\n"
                +"1\t2\t1\t0\t5\t1\t1\t\n1\t2\t1\t0\t5\t2\tNaN\t\n"
                +"1\t2\t2\t0\t3\t1\t4\t\n";
        Path f=dir.resolve("objects.gz");
        try(var out=new GZIPOutputStream(Files.newOutputStream(f))) {
            out.write(0xff);out.write(0xfe);out.write(text.getBytes(StandardCharsets.UTF_16LE));
        }
        assertEquals(0,run(f,"objects","--metric","Ki67 puncta","--positive-at-least","1"));
        var rows=Files.readAllLines(dir.resolve("objects/summary.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("1\t2\t0\t1\tKi67 puncta\t4\t3\t1\t3\t1\t1\t0\t2\t2\t0.66666"));
        assertEquals("1\t2\t0\t2\tKi67 puncta\t1\t1\t0\t4\t4\t4\t4\t4\t1\t1",rows.get(2));
        assertTrue(Files.readString(dir.resolve("objects/observations.tsv")).contains("\tNaN"));
        assertTrue(Files.readString(dir.resolve("objects/WARNINGS.md")).contains("missing"));
    }

    @Test void authorTableAndAllMissing() throws Exception {
        var f=Files.writeString(dir.resolve("study.csv"),"Treatment,Signal,Other\n\"control, A\",-1,.\n\"control, A\",2,.\nOther,NA,3\n");
        var metrics=Files.writeString(dir.resolve("metrics"),"Signal\nOther\n");
        assertEquals(0,run(f,"table","--layout","table","--delimiter","comma","--group-by","Treatment","--metrics",metrics.toString()));
        var rows=Files.readAllLines(dir.resolve("table/summary.tsv"));
        assertTrue(rows.contains("control, A\tSignal\t2\t2\t0\t1\t0.5\t0.5\t-1\t2\tNA\tNA"));
        assertTrue(rows.contains("Other\tSignal\t1\t0\t1\tNA\tNA\tNA\tNA\tNA\tNA\tNA"));
        assertEquals(4,Files.readAllLines(dir.resolve("table/observations.tsv")).size());
    }

    @Test void optInFiltersPreserveExclusionsAndBounds() throws Exception {
        var file=Files.writeString(dir.resolve("well"),
                "Row\tColumn\tCells Area\tCells B\n1\t1\t130\t2\n1\t2\t120\t1\n1\t2\t200\tNaN\n1\t2\t1400\t4\n1\t2\t1000\t4\n");
        var list=Files.writeString(dir.resolve("omit.tsv"),"Row\tColumn\n1\t1\n");
        assertEquals(0,run(file,"closed","--metric","Cells Area","--exclude-wells",list.toString(),
                "--complete-prefix","Cells ","--range-column","Cells Area","--min","120","--max","1000"));
        assertTrue(Files.readString(dir.resolve("closed/summary.tsv")).contains("Cells Area\t2\t2\t0\t1120\t560\t560"));
        String exclusions=Files.readString(dir.resolve("closed/excluded.tsv"));
        assertTrue(exclusions.contains("excluded_well") && exclusions.contains("above_range") && exclusions.contains("missing_required_measurement"));
        assertEquals(0,run(file,"open","--metric","Cells Area","--range-column","Cells Area","--range-rule","open","--min","120","--max","1000"));
        assertTrue(Files.readString(dir.resolve("open/excluded.tsv")).contains("below_range"));
    }

    @Test void plateSpecificExclusionsAndExplicitMeasuredFeatures() throws Exception {
        var file=Files.writeString(dir.resolve("plate"),"Row\tColumn\tPlane\tArea\tID\tSignal\n"
                +"1\t1\t1\t100\tNaN\t2\n1\t2\t1\t120\tNaN\t7\n1\t2\t1\t130\t2\tNaN\n1\t2\t2\t200\t1\t8\n");
        var wells=Files.writeString(dir.resolve("plates.tsv"),"plate\tRow\tColumn\nA\t1\t1\nB\t1\t2\n");
        var columns=Files.writeString(dir.resolve("selected.txt"),"Area\nSignal\n");
        assertEquals(0,run(file,"single-plane","--metric","Area","--plane","1","--exclude-wells",wells.toString(),
                "--exclusion-plate","A","--complete-columns",columns.toString()));
        assertTrue(Files.readString(dir.resolve("single-plane/summary.tsv")).contains("Area\t1\t1\t0\t120\t120\t120"));
        assertEquals(4,Files.readAllLines(dir.resolve("single-plane/excluded.tsv")).size());
        assertEquals(2,run(file,"missing-plate","--metric","Area","--exclude-wells",wells.toString()));
    }

    @Test void ambiguousMetricAndNonNumericAbortTransaction() throws Exception {
        var duplicate=Files.writeString(dir.resolve("ambig"),"Row\tColumn\tX\tX\n1\t2\t3\t4\n");
        assertEquals(0,run(duplicate,"headers","--column-list","true"));
        assertEquals(5,Files.readAllLines(dir.resolve("headers/columns.tsv")).size());
        assertEquals(2,run(duplicate,"duplicated","--metric","X"));
        var invalid=Files.writeString(dir.resolve("bad"),"Row\tColumn\tX\n1\t1\t0\n1\t2\tinvalid\n");
        assertEquals(2,run(invalid,"failed","--metric","X"));
        assertFalse(Files.exists(dir.resolve("failed/observations.tsv")));
        assertTrue(Files.readString(dir.resolve("failed/WARNINGS.md")).contains("source record 3"));
        assertEquals(3,run(dir.resolve("missing"),"missinginput","--metric","X"));
    }
}
