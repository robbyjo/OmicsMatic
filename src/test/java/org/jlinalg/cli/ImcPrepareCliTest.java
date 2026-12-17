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
import static org.jlinalg.cli.ImcPrepareCli.*;

class ImcPrepareCliTest {
    @TempDir Path dir;
    static final String HEADER="Start_push\tEnd_push\tPushes_duration\tX\tY\tZ\tDNA(Ir191Di)\tCD3(Er170Di)\tCD45(Sm152Di)\n";
    static final String PANEL="Metal Tag,full,ilastik\nIr191,1,1\nSm152,1,0\nEr170,0,1\n";
    static final String DATA=HEADER+"1\t2\t1\t1\t1\t0\t3\t4\t1\n"
            +"1\t2\t1\t0\t1\t0\t3\t4\t1\n1\t2\t1\t1\t0\t0\t3\t4\t1\n1\t2\t1\t0\t0\t0\t54.25\t54\t700\n";

    Path call(int code,String data,String panel,String... options) throws Exception {
        Path src=dir.resolve("test.txt"),csv=dir.resolve("panel.csv"),out=dir.resolve("out");
        if (data!=null) Files.writeString(src,data);
        if (panel!=null) Files.writeString(csv,panel);
        var args=new ArrayList<>(List.of("convert","--input",src.toString(),"--panel",csv.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            int rc=run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,rc,log.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var paths=Files.list(out)) {
                assertFalse(paths.anyMatch(x->x.toString().endsWith(".tiff") || x.toString().endsWith(".csv")));
            }
        }
        return out;
    }

    @Test void fullConversion() throws Exception {
        Path out=call(0,DATA,PANEL);
        assertEquals("Sm152\nIr191",Files.readString(out.resolve("acquisition_full.csv")));
        assertEquals("Er170\nIr191",Files.readString(out.resolve("acquisition_ilastik.csv")));
        assertEquals(54.25,CellProfilerTiff.read(out.resolve("acquisition.ome.tiff"),1).samples()[0]);
        assertEquals(3,CellProfilerTiff.read(out.resolve("acquisition_full.tiff"),2).labels()[0]);
        assertEquals(54,CellProfilerTiff.read(out.resolve("acquisition_ilastik.tiff"),1).labels()[0]);
        assertEquals(2850,CellProfilerTiff.read(out.resolve("crop.tiff"),1).labels()[0]);
        assertEquals(-1,Files.mismatch(out.resolve("crop.tiff"),out.resolve("acquisition_ilastik_s2.tiff")));
    }
    @Test void unfilteredTruncatesFractionalSamples() throws Exception {
        Path out=call(0,DATA,PANEL,"--hpf","off");
        assertEquals(54,CellProfilerTiff.read(out.resolve("acquisition_full.tiff"),2).labels()[0]);
        assertEquals(700,CellProfilerTiff.read(out.resolve("acquisition_full.tiff"),1).labels()[0]);
    }
    @Test void physicalCrop() throws Exception {
        Path out=call(0,DATA,PANEL,"--crop-um","1","--pixel-um","1","--crop-at","1,1");
        assertTrue(Files.readString(out.resolve("crop.tsv")).contains("1\t1\t2\t2\t0.5\t1.0\t1.0\tNA"));
        assertEquals(2,CellProfilerTiff.read(out.resolve("crop.tiff"),1).height());
    }
    @Test void directCropClampsToLastOrigin() throws Exception {
        assertEquals(new Crop(7,4,5,5,-1),crop(12,9,5,"20,30","unused"));
    }
    @Test void seededReproducibility() throws Exception {
        assertEquals(crop(101,100,40,null,"A"),crop(101,100,40,null,"A"));
        assertNotEquals(crop(101,100,40,null,"A"),crop(101,100,40,null,"B"));
    }
    @Test void bilinearCornersAndInterior() {
        float[] samples={0,16,32,48};
        assertEquals(0,interpolate(samples,2,2,0,0));
        assertEquals(48,interpolate(samples,2,2,3,3));
        assertEquals(12,interpolate(samples,2,2,1,1));
        assertEquals(36,interpolate(samples,2,2,2,2));
    }
    @Test void isotopeLabels() throws Exception {
        assertEquals(new Channel("CD3(A)","Er170",170),channel("CD3(A)(Er170Di)"));
        assertEquals(new Channel("","Ir191",191),channel("(Ir191)"));
    }
    @Test void missingInput() throws Exception { call(3,null,PANEL); }
    @Test void missingPanel() throws Exception { call(3,DATA,null); }
    @Test void invalidHeader() throws Exception { call(2,"invalid",PANEL); }
    @Test void emptyImage() throws Exception { call(2,HEADER,PANEL); }
    @Test void duplicateCoordinates() throws Exception { call(2,DATA.replace("\t0\t0\t0\t54.25","\t1\t1\t0\t54.25"),PANEL); }
    @Test void incompleteGrid() throws Exception { call(2,DATA.substring(0,DATA.lastIndexOf("\n1")+1),PANEL); }
    @Test void mixedChannels() throws Exception { call(2,DATA.replace("Er170","Ir191"),PANEL); }
    @Test void unknownTag() throws Exception { call(2,DATA,PANEL.replace("Er170","Dy162")); }
    @Test void disabledUnknownTagAllowed() throws Exception { call(0,DATA,PANEL+"Dy162,0,0\n"); }
    @Test void duplicatePanelTag() throws Exception { call(2,DATA,PANEL+"Ir191,0,1\n"); }
    @Test void invalidFlag() throws Exception { call(2,DATA,PANEL.replace("Ir191,1","Ir191,2")); }
    @Test void badCropScale() throws Exception { call(2,DATA,PANEL,"--crop-um","50"); }
    @Test void incompatibleSettings() throws Exception { call(2,DATA,PANEL,"--crop-at","0,0","--seed-name","test"); }
    @Test void outOfRangeCounts() throws Exception { call(2,DATA.replace("700","65536"),PANEL,"--hpf","off"); }
    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-5"})
    void invalidThreshold(String v) throws Exception { call(2,DATA,PANEL,"--hpf",v); }
    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","bad"})
    void invalidSignal(String v) throws Exception { call(2,DATA.replace("54.25",v),PANEL); }
}
