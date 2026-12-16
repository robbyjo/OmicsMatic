/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MacsiqStitchTest {
    @TempDir Path dir;

    @FunctionalInterface interface Signal {int value(int x,int y,int z);}

    private static int texture(int x,int y,int z) {
        int h=x*73856093 ^ y*19349663 ^ z*83492791;
        h^=h>>>16; h*=0x45d9f3b; h^=h>>>16;
        return h & 16383;
    }

    private void write(String name,int w,int h,int depth,Signal signal) throws Exception {
        var writer=ImageIO.getImageWritersByFormatName("TIFF").next();
        try(var output=ImageIO.createImageOutputStream(dir.resolve(name).toFile())) {
            writer.setOutput(output);
            writer.prepareWriteSequence(null);
            for(int z=0;z<depth;z++) {
                var image=new BufferedImage(w,h,BufferedImage.TYPE_USHORT_GRAY);
                for(int y=0;y<h;y++) for(int x=0;x<w;x++) image.getRaster().setSample(x,y,0,signal.value(x,y,z));
                writer.writeToSequence(new IIOImage(image,null,null),writer.getDefaultWriteParam());
            }
            writer.endWriteSequence();
        } finally {writer.dispose();}
    }

    private Path layout(String... rows) throws Exception {
        Path p=dir.resolve("tiles.tsv");
        Files.writeString(p,"tile\tpath\tx\ty\tz\n"+String.join("\n",rows)+"\n");
        return p;
    }

    private Path run(String operation,String target,Path table,Map<String,String> settings) throws Exception {
        Path result=Files.createDirectory(dir.resolve(target));
        var options=new HashMap<>(settings);
        options.put("tiles",table.toString());
        MacsiqStitch.run(operation,options,result,new HashMap<>(),new ArrayList<>());
        return result;
    }

    private static List<String[]> data(Path t) throws Exception {
        return Files.readAllLines(t).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }

    @Test void recoversTranslationsInXyzAndReconstructsCoveredVoxels() throws Exception {
        int[][] origins={{0,0,0},{22,0,0},{0,19,0},{22,19,1}};
        int[][] nominal={{0,0,0},{21,1,0},{1,18,0},{22,19,0}};
        String[] rows=new String[4];
        for(int i=0;i<origins.length;i++) {
            int[] o=origins[i],n=nominal[i];
            String file="tile-"+i+".tif";
            write(file,32,30,5,(x,y,z)->texture(x+o[0],y+o[1],z+o[2]));
            rows[i]="T"+i+"\t"+file+"\t"+n[0]+"\t"+n[1]+"\t"+n[2];
        }
        Path result=run("stitch","result",layout(rows),Map.of("search-xy","2","search-z","1","min-ncc","0.95"));
        var poses=data(result.resolve("poses.tsv"));
        for(int i=0;i<4;i++) for(int d=0;d<3;d++)
            assertEquals(origins[i][d],Double.parseDouble(poses.get(i)[2+d]),1e-8);
        var edges=data(result.resolve("edges.tsv"));
        assertEquals(6,edges.size());
        for(var e:edges) {assertEquals("accepted",e[9]);assertEquals(1,Double.parseDouble(e[5]),1e-10);}
        var geometry=data(result.resolve("geometry.tsv")).get(0);
        assertArrayEquals(new String[]{"0","0","0","54","49","6"},java.util.Arrays.copyOf(geometry,6));
        long empty=0;
        for(int z=0;z<6;z++) {
            var image=CellProfilerTiff.read(result.resolve("mosaic.tif"),z+1);
            for(int y=0;y<49;y++) for(int x=0;x<54;x++) {
                boolean covered=false;
                for(int[] o:origins) covered|=x>=o[0] && x<o[0]+32 && y>=o[1] && y<o[1]+30 && z>=o[2] && z<o[2]+5;
                if(!covered) empty++;
                assertEquals(covered?texture(x,y,z):0,image.raster().getSample(x,y,0));
            }
        }
        assertEquals(empty,Long.parseLong(geometry[11]));
    }

    @Test void measuresTranslationsUnderPositiveGainAndOffsetAndBoundsSampling() throws Exception {
        write("a.tif",384,12,1,(x,y,z)->texture(x,y,0));
        write("b.tif",384,12,1,(x,y,z)->2*texture(x+10,y+8,0)+3000);
        var tiles=MacsiqTile.readLayout(layout("A\ta.tif\t0\t0\t0","B\tb.tif\t9\t8\t0"));
        var e=MacsiqRegistration.compare(tiles,0,1,new MacsiqTile.Cache(),1,2,32,0.9,true);
        assertTrue(e.usable());
        assertTrue(e.samples()<=32);assertEquals(10,e.dx());assertEquals(8,e.dy());assertEquals(1,e.score(),1e-9);
    }

    @Test void fusesThreeAxesAtFractionalSignedOriginFromSeparateSlices() throws Exception {
        for(int z=0;z<3;z++) {final int plane=z;write("s"+z+".tif",6,6,1,(x,y,k)->40*x+80*y+400*plane);}
        Files.writeString(dir.resolve("slices.txt"),"s0.tif\ns1.tif\ns2.tif\n");
        Path result=run("fuse","signed",layout("first\tslices.txt\t-1.25\t-0.25\t0.25"),
                Map.of("voxel-x-um","2","voxel-y-um","2","voxel-z-um","5"));
        var row=data(result.resolve("geometry.tsv")).get(0);
        assertArrayEquals(new String[]{"-1","0","0","6","6","3","2.0","2.0","5.0"},java.util.Arrays.copyOf(row,9));
        var plane=CellProfilerTiff.read(result.resolve("mosaic.tif"),2);
        assertEquals(570,plane.raster().getSample(2,2,0)); // (2.25,2.25,0.75)
    }

    @Test void weightsAndMaxUseDeclaredOverlapAndZeroFillsGap() throws Exception {
        write("a.tif",7,7,1,(x,y,z)->10);write("b.tif",7,7,1,(x,y,z)->50);
        Path tiles=layout("a\ta.tif\t0\t0\t0","b\tb.tif\t3\t0\t0","c\ta.tif\t11\t0\t0");
        for(String op:List.of("mean","max","linear")) {
            var r=run("fuse",op,tiles,Map.of("blend",op));var img=CellProfilerTiff.read(r.resolve("mosaic.tif"),1).raster();
            assertEquals(switch(op) {case "mean"->30; case "max"->50; default->18;},img.getSample(3,3,0));
            assertEquals(0,img.getSample(10,3,0));assertEquals("7",data(r.resolve("geometry.tsv")).get(0)[11]);
        }
    }

    @Test void rejectsUninformativeOrAmbiguousOverlapAndDisconnectedGraph() throws Exception {
        write("flat.tif",24,24,1,(x,y,z)->42);
        var tiles=MacsiqTile.readLayout(layout("a\tflat.tif\t0\t0\t0","b\tflat.tif\t4\t0\t0"));
        var flat=MacsiqRegistration.compare(tiles,0,1,new MacsiqTile.Cache(),1,0,128,0.5,true);
        assertEquals("constant-overlap",flat.status());
        var constantTiles=tiles;
        assertThrows(java.io.IOException.class,()->MacsiqPoses.solve(constantTiles,List.of(flat)));
        write("repeated.tif",24,24,1,(x,y,z)->(x%2)*600);
        tiles=MacsiqTile.readLayout(layout("a\trepeated.tif\t0\t0\t0","b\trepeated.tif\t4\t0\t0"));
        var ambiguous=MacsiqRegistration.compare(tiles,0,1,new MacsiqTile.Cache(),1,0,1024,0.5,true);
        assertEquals("ambiguous-maximum",ambiguous.status());
    }

    @Test void rejectsSaturatedConstantFieldsAndRecoversContrastNearSaturation() throws Exception {
        write("saturated.tif",21,69,1,(x,y,z)->65535);
        var tiles=MacsiqTile.readLayout(layout("a\tsaturated.tif\t0\t0\t0","b\tsaturated.tif\t0\t0\t0"));
        var constant=MacsiqRegistration.compare(tiles,0,1,new MacsiqTile.Cache(),0,0,8192,0.5,true);
        assertEquals(1449,constant.samples());
        assertEquals("constant-overlap",constant.status());
        write("high.tif",21,69,1,(x,y,z)->65532+(texture(x,y,z)&3));
        var high=MacsiqTile.readLayout(layout("a\thigh.tif\t0\t0\t0","b\thigh.tif\t0\t0\t0"));
        var signal=MacsiqRegistration.compare(high,0,1,new MacsiqTile.Cache(),0,0,8192,0.9,true);
        assertTrue(signal.usable());assertEquals(1,signal.score(),1e-12);
    }

    @Test void smallBudgetUsesAvailableDistinctVoxelsAcrossThreeDimensions() throws Exception {
        write("small.tif",3,3,3,MacsiqStitchTest::texture);
        var tiles=MacsiqTile.readLayout(layout("a\tsmall.tif\t0\t0\t0","b\tsmall.tif\t0\t0\t0"));
        var edge=MacsiqRegistration.compare(tiles,0,1,new MacsiqTile.Cache(),0,0,16,0.9,true);
        assertTrue(edge.usable());assertEquals(16,edge.samples());assertEquals(1,edge.score(),1e-12);
    }

    @Test void allCycleEdgesContributeToAnchoredLeastSquares() throws Exception {
        write("a.tif",24,24,1,(x,y,z)->42);
        var tiles=MacsiqTile.readLayout(layout("a\ta.tif\t0\t0\t0","b\ta.tif\t10\t0\t0","c\ta.tif\t20\t0\t0"));
        var e=List.of(edge(0,1,10),edge(1,2,10),edge(0,2,21));
        var solved=MacsiqPoses.solve(tiles,e);
        assertEquals(0,solved[0][0]);assertEquals(10+1.0/3,solved[1][0],1e-10);assertEquals(20+2.0/3,solved[2][0],1e-10);
    }

    private static MacsiqRegistration.Edge edge(int a,int b,int dx) {
        return new MacsiqRegistration.Edge(a,b,dx,0,0,1,0,50,false,"accepted");
    }
}
