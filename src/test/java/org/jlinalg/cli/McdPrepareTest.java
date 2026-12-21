/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.*;
import static org.junit.jupiter.api.Assertions.*;

class McdPrepareTest {
    @TempDir Path dir;

    private static final String XML="""
            <MCDSchema xmlns="http://www.fluidigm.com/IMC/MCDSchema_V2_0.xsd">
            <Slide><ID>0</ID><Filename>private</Filename></Slide>
            <Panorama><ID>1</ID><SlideID>0</SlideID></Panorama>
            <AcquisitionROI><ID>8</ID><PanoramaID>1</PanoramaID></AcquisitionROI>
            <Acquisition>
              <ID>7</ID><AcquisitionROIID>8</AcquisitionROIID>
              <AblationDistanceBetweenShotsX>1</AblationDistanceBetweenShotsX>
              <AblationDistanceBetweenShotsY>1</AblationDistanceBetweenShotsY>
              <DataStartOffset>1</DataStartOffset><DataEndOffset>41</DataEndOffset>
              <SegmentDataFormat>Float</SegmentDataFormat><ValueBytes>4</ValueBytes>
              <MaxX>2</MaxX><MaxY>1</MaxY>
            </Acquisition>
            """+channel(0,"X","X")+channel(1,"Y","Y")+channel(2,"Z","Z")
            +channel(4,"Sm(147)","B")+channel(3,"Yb(172)","A &amp; C")+"</MCDSchema>";

    private static String channel(int i,String name,String label) {
        return "<AcquisitionChannel><ID>"+i+"</ID><OrderNumber>"+i+"</OrderNumber><AcquisitionID>7</AcquisitionID>"
                +"<ChannelName>"+name+"</ChannelName><ChannelLabel>"+label+"</ChannelLabel></AcquisitionChannel>";
    }

    private Path file(String xml,float... data) throws Exception {
        var path=dir.resolve("example.MCD");
        if (data.length==0) data=new float[]{1,0,1,2.25f,5,0,0,0,3.5f,4};
        var buf=ByteBuffer.allocate(41).order(ByteOrder.LITTLE_ENDIAN);
        buf.put((byte)0);
        for (float v:data) buf.putFloat(v);
        Files.write(path,buf.array());
        Files.writeString(path,xml+"<MCDPublic/>",StandardCharsets.UTF_16LE,StandardOpenOption.APPEND);
        return path;
    }

    private Path invoke(int expected,String mode,Path input,String... extra) throws Exception {
        var out=dir.resolve("run-"+UUID.randomUUID());
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,ImcPrepareCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            String code=expected==2?"FAIL2":"SKIP3";
            assertTrue(log.toString().contains(code));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            assertFalse(Files.exists(out.resolve("acquisition.ome.tiff")));
        }
        return out;
    }

    @Test void lastSchemaAndStoredOrder() throws Exception {
        var f=file("<MCDSchema/>"+XML);
        var a=McdSchema.read(f).get(0);
        assertEquals(7,a.id());
        assertEquals(8,a.roi());
        var i=McdPixels.read(f,a);
        assertEquals(2,i.width());
        assertEquals(1,i.height());
        assertEquals(new ImcPrepareCli.Channel("A & C","Yb172",172),i.channels().get(0));
        assertArrayEquals(new float[]{3.5f,2.25f},i.pixels()[0]);
        assertArrayEquals(new float[]{4,5},i.pixels()[1]);
        var inventory=invoke(0,"list",f);
        assertTrue(Files.readString(inventory.resolve("acquisitions.tsv")).contains("7\t0\t8\t2\t1\t2\t1.0\t1.0\t1\t41"));
        String channels=Files.readString(inventory.resolve("channels.tsv"));
        assertTrue(channels.contains("7\t1\tYb172\tA & C"));
        assertFalse(channels.contains("private"));
    }

    @Test void exportAndConvertShareRawImage() throws Exception {
        var f=file(XML);
        var panel=Files.writeString(dir.resolve("panel.csv"),"Metal Tag,full,ilastik\nYb172,1,0\nSm147,1,1\n");
        var raw=invoke(0,"export",f,"--acquisition","7","--pixel-um","1");
        var stacks=invoke(0,"convert",f,"--acquisition","7","--panel",panel.toString(),"--pixel-um","1");
        assertEquals(-1,Files.mismatch(raw.resolve("acquisition.ome.tiff"),stacks.resolve("acquisition.ome.tiff")));
        assertEquals("Sm147\nYb172",Files.readString(stacks.resolve("acquisition_full.csv")));
        assertTrue(Files.exists(stacks.resolve("crop.tiff")));
        assertFalse(Files.exists(raw.resolve("crop.tiff")));
    }

    @ParameterizedTest
    @CsvSource({
        "Schema_V2_0,Schema_V1_0", "Float,Double", "ValueBytes>4,ValueBytes>8",
        "MaxX>2,MaxX>1", "MaxY>1,MaxY>0", "DataEndOffset>41,DataEndOffset>42",
        "DataStartOffset>1,DataStartOffset>-1", "DataEndOffset>41,DataEndOffset>40",
        "SlideID>0,SlideID>9", "PanoramaID>1,PanoramaID>2", "AcquisitionROIID>8,AcquisitionROIID>7",
        "AcquisitionID>7,AcquisitionID>1", "OrderNumber>4,OrderNumber>3", "OrderNumber>4,OrderNumber>5",
        "Sm(147),Yb(172)", "Sm(147),Sm147", "ChannelName>Z,ChannelName>Y",
        "ShotsX>1,ShotsX>NaN", "ChannelLabel>B,ChannelLabel>&bogus;", "ChannelLabel>B,ChannelLabel>&#9;B"
    })
    void invalidMetadata(String before,String after) throws Exception {
        var f=file(XML.replace(before,after));
        assertThrows(IOException.class,()->McdSchema.read(f));
    }

    @Test void truncatedOrOverlapping() throws Exception {
        var truncated=file(XML+"<MCDSchema>");
        assertThrows(IOException.class,()->McdSchema.read(truncated));
        var overlap=file(XML.replace("</Slide>","<ImageStartOffset>2</ImageStartOffset><ImageEndOffset>5</ImageEndOffset></Slide>"));
        assertThrows(IOException.class,()->McdSchema.read(overlap));
    }

    @ParameterizedTest
    @ValueSource(floats={1,-1,0.5f,2,Float.NaN,Float.POSITIVE_INFINITY})
    void malformedGrid(float x) throws Exception {
        var f=file(XML,1,0,1,2,3,x,0,0,2,1);
        invoke(2,"export",f,"--acquisition","7");
    }

    @Test void nonfiniteSignalAndUnknownAcquisition() throws Exception {
        invoke(3,"list",dir.resolve("absent.mcd"));
        var f=file(XML,1,0,1,2,Float.NaN,0,0,0,1,2);
        invoke(0,"list",f);
        invoke(2,"export",f,"--acquisition","7");
        invoke(2,"convert",f);
        invoke(2,"export",f,"--acquisition","1");
    }

    @Test void unequalPitchRequiresUncalibratedExport() throws Exception {
        var f=file(XML.replace("ShotsY>1","ShotsY>2"));
        invoke(2,"export",f,"--acquisition","7","--pixel-um","1");
        var raw=invoke(0,"export",f,"--acquisition","7");
        assertTrue(Files.readString(raw.resolve("WARNINGS.md")).contains("--pixel-um"));
    }
}
