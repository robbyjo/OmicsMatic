/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class VistosegCountTest {
    @TempDir Path temp;
    private static int[] labels(boolean[] mask,int w,int h) {
        int[] id=new int[mask.length], queue=new int[mask.length];
        int next=0;
        for (int i=0;i<mask.length;i++) {
            if (!mask[i] || id[i]!=0) continue;
            id[i]=++next; queue[0]=i;
            int last=1;
            for (int j=0;j<last;j++) {
                int p=queue[j];
                for (int y=Math.max(0,p/w-1);y<=Math.min(h-1,p/w+1);y++)
                    for (int x=Math.max(0,p%w-1);x<=Math.min(w-1,p%w+1);x++) {
                        int q=y*w+x;
                        if (mask[q] && id[q]==0) { id[q]=next; queue[last++]=q; }
                    }
            }
        }
        return id;
    }
    @Test void allModesMatchAnIndependentPixelFloodFill() throws Exception {
        var random=new Random(7624);
        for (int trial=0;trial<120;trial++) {
            int w=15,h=11,r=1+random.nextInt(4);
            var spots=new ArrayList<VistosegGeometry.Spot>();
            for (int i=0;i<6;i++) spots.add(new VistosegGeometry.Spot(random.nextInt(w),random.nextInt(h)));
            boolean[] grid=new boolean[w*h],positive=new boolean[w*h];
            var rows=new BitSet[h];
            for (int y=0;y<h;y++) {
                rows[y]=new BitSet();
                for (int x=0;x<w;x++) {
                    int p=y*w+x;
                    positive[p]=random.nextDouble()<0.33;
                    if (positive[p]) rows[y].set(x);
                    for (var s:spots) if (sq(x-s.x())+sq(y-s.y())<=r*r) grid[p]=true;
                }
            }
            int[] spotIds=labels(grid,w,h), nucleus=labels(positive,w,h);
            var geometry=new VistosegGeometry(spots,r,w,h);
            var mask=new VistosegMask(w,h,rows);
            var legacy=geometry.measure(mask,false,true);
            var latest=geometry.measure(mask,true,false);
            var areaOnly=geometry.measure(mask,false,false);
            assertArrayEquals(latest.coverage(),areaOnly.coverage());
            assertArrayEquals(latest.fragments(),areaOnly.fragments());
            for (int i=0;i<spots.size();i++) {
                var s=spots.get(i);
                int id=spotIds[s.y()*w+s.x()];
                int area=0,count=0,centroids=0;
                boolean[] cut=new boolean[w*h];
                var whole=new HashSet<Integer>();
                var sums=new HashMap<Integer,int[]>();
                for (int p=0;p<w*h;p++) {
                    if (nucleus[p]>0) {
                        int[] t=sums.computeIfAbsent(nucleus[p],key->new int[3]);
                        t[0]+=p%w; t[1]+=p/w; t[2]++;
                    }
                    if (spotIds[p]==id) {
                        area++;
                        if (positive[p]) { cut[p]=true; count++; whole.add(nucleus[p]); }
                    }
                }
                for (int[] t:sums.values()) {
                    double dx=(double)t[0]/t[2]-s.x(),dy=(double)t[1]/t[2]-s.y();
                    if (dx*dx+dy*dy<=r*r) centroids++;
                }
                assertEquals(whole.size(),legacy.intersecting()[i]);
                assertEquals(Arrays.stream(labels(cut,w,h)).max().orElse(0),latest.fragments()[i]);
                assertEquals((double)count/area,latest.coverage()[i]);
                assertEquals(centroids,latest.centroids()[i]);
            }
        }
    }
    private static int sq(int x) { return x*x; }
    private String[] args(String mask,String pos,String scale,String name,String mode) {
        return new String[]{"count","--mask",temp.resolve(mask).toString(),"--positions",temp.resolve(pos).toString(),
            "--scalefactors",temp.resolve(scale).toString(),"--out",temp.resolve(name).toString(),"--count-mode",mode};
    }
    private int call(String[] args) {
        var log=new PrintStream(new ByteArrayOutputStream());
        return VistosegCli.run(args,log,log);
    }
    private void files() throws Exception {
        Files.writeString(temp.resolve("positions.csv"),"barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\nA,0,1,2,2.5,1.5\n");
        Files.writeString(temp.resolve("scale.json"),"{\"spot_diameter_fullres\":2.0}\n");
        var image=new BufferedImage(5,5,BufferedImage.TYPE_BYTE_GRAY);
        image.getRaster().setSample(1,2,0,255);
        assertTrue(ImageIO.write(image,"png",temp.resolve("mask.png").toFile()));
    }
    @Test void tablePreservesOffTissueAndRoundsOneBasedPixelCoordinates() throws Exception {
        files();
        assertEquals(0,call(args("mask.png","positions.csv","scale.json","result","centroid")));
        assertEquals(List.of("barcode,tissue,row,col,imagerow,imagecol,Nnuclei,Pnuclei,CNnuclei","A,0,1,2,2.5,1.5,1,0.2,1"),
                Files.readAllLines(temp.resolve("result/tissue_spot_counts.csv")));
    }
    @Test void legacyHeaderAndOutputAreSourceCompatible() throws Exception {
        files();
        assertEquals(0,call(args("mask.png","positions.csv","scale.json","legacy","legacy")));
        assertEquals("A,0,1,2,2.5,1.5,1",Files.readAllLines(temp.resolve("legacy/tissue_spot_counts.csv")).get(1));
        assertTrue(Files.readString(temp.resolve("legacy/tissue_spot_counts.csv")).startsWith("barcode,tissue,row,col,imagerow,imagecol,count"));
    }
    @Test void missingMaskSkipsWithARecoveryMessage() throws Exception {
        files();
        assertEquals(3,call(args("absent.mat","positions.csv","scale.json","skip","legacy")));
        assertTrue(Files.readString(temp.resolve("skip/WARNINGS.md")).contains("absent.mat"));
        assertFalse(Files.exists(temp.resolve("skip/tissue_spot_counts.csv")));
    }
    @Test void failedCoordinateDoesNotPublishRows() throws Exception {
        files();
        Files.writeString(temp.resolve("positions.csv"),"A,1,1,2,12,1\n");
        assertEquals(2,call(args("mask.png","positions.csv","scale.json","fail","overlap")));
        assertTrue(Files.readString(temp.resolve("fail/WARNINGS.md")).contains("outside"));
        assertFalse(Files.exists(temp.resolve("fail/tissue_spot_counts.csv")));
    }
}
