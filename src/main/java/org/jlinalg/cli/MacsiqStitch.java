/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

final class MacsiqStitch {
    private MacsiqStitch() {}
    static final Set<String> STITCH=Set.of("tiles","out","search-xy","search-z","min-ncc","max-samples","subpixel",
                                           "blend","voxel-x-um","voxel-y-um","voxel-z-um");
    static final Set<String> FUSE=Set.of("tiles","out","blend","voxel-x-um","voxel-y-um","voxel-z-um");
    static final String HELP="""
            macsiqview stitch --tiles tiles.tsv --out NEW [--search-xy 4 --search-z 0]
              [--min-ncc 0.5 --max-samples 8192 --subpixel true --blend mean|linear|max]
            macsiqview fuse --tiles poses.tsv --out NEW [--blend mean|linear|max]
              Both accept --voxel-x-um X --voxel-y-um Y --voxel-z-um Z for physical calibration.
              Tile TSV: tile, path, x, y, z (tab-separated). Coordinates are voxel centers in pixels/planes.
              Path is a grayscale TIFF stack or .txt list of single TIFF slices. Output: mosaic.tif,
              poses.tsv and geometry.tsv. Stitch also reports displacement and correlation in edges.tsv.
            """;

    static void run(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path layout=Path.of(FollowupSupport.required(opts,"tiles"));
        var tiles=MacsiqTile.readLayout(layout);
        var cache=new MacsiqTile.Cache();
        String blend=opts.getOrDefault("blend","mean");
        MacsiqFusion.Blend method;
        try { method=MacsiqFusion.Blend.valueOf(blend.toUpperCase(Locale.ROOT)); }
        catch(IllegalArgumentException bad) { throw new IOException("Choose --blend mean, linear or max"); }
        String[] spacing={"NA","NA","NA"};
        int calibrated=0;
        for(int d=0;d<3;d++) {
            String key="voxel-"+"xyz".charAt(d)+"-um";
            if(opts.containsKey(key)) {
                double value=Double.parseDouble(opts.get(key));
                if(!(value>0 && Double.isFinite(value))) throw new IOException(key+" must be finite and positive");
                spacing[d]=Double.toString(value);calibrated++;
            }
        }
        if(calibrated!=0 && calibrated!=3) throw new IOException("Supply all three voxel sizes in micrometers");
        double[][] poses=MacsiqPoses.nominal(tiles);
        if(op.equals("stitch")) {
            int xy=Integer.parseInt(opts.getOrDefault("search-xy","4"));
            int z=Integer.parseInt(opts.getOrDefault("search-z","0"));
            int samples=Integer.parseInt(opts.getOrDefault("max-samples","8192"));
            double minimum=Double.parseDouble(opts.getOrDefault("min-ncc","0.5"));
            boolean refine=FollowupSupport.bool(opts,"subpixel",true);
            if(xy<0 || z<0 || xy>1024 || z>1024 || (2L*xy+1)*(2L*xy+1)*(2L*z+1)>2000000)
                throw new IOException("Reduce the nonnegative displacement search to at most two million offsets per edge");
            if(samples<16 || samples>2000000 || !(minimum>=0 && minimum<=1))
                throw new IOException("Set max-samples within 16..2000000 and min-ncc within 0..1");
            List<MacsiqRegistration.Edge> edges=measure(tiles,cache,xy,z,samples,minimum,refine);
            var reasons=new TreeMap<String,Integer>();
            for(var e:edges) reasons.merge(e.status(),1,Integer::sum);
            try { poses=MacsiqPoses.solve(tiles,edges); }
            catch(IOException failed) {throw new IOException(failed.getMessage()+". Pairwise evidence "+reasons,failed);}
            try(var tab=VariantScoreAnalysis.output(dir,"edges.tsv","a","b","dx","dy","dz","ncc","runner_up","samples","search_boundary","status","fit_residual_voxels")) {
                int boundary=0, inconsistent=0;
                for(var e:edges) {
                    double residual=Double.NaN;
                    if(e.usable()) {
                        double[] a=poses[e.i()],b=poses[e.j()];
                        residual=Math.hypot(Math.hypot(b[0]-a[0]-e.dx(),b[1]-a[1]-e.dy()),b[2]-a[2]-e.dz());
                        if(residual>1) inconsistent++;
                        if(e.atBoundary()) boundary++;
                    }
                    tab.printRecord(tiles.get(e.i()).id(),tiles.get(e.j()).id(),e.dx(),e.dy(),e.dz(),number(e.score()),
                            number(e.runnerUp()),e.samples(),e.atBoundary(),e.status(),number(residual));
                }
                if(reasons.size()>1) warnings.add("Some candidate overlaps were rejected: "+reasons+". Inspect edges.tsv.");
                if(boundary>0) warnings.add(boundary+" accepted overlaps peaked at the search boundary. Inspect edges.tsv and consider a wider search.");
                if(inconsistent>0) warnings.add(inconsistent+" accepted overlaps disagree with the global fit by more than one voxel. Inspect the edge residuals.");
            }
            manifest.put("registration","translation, sampled normalized correlation, anchored weighted least squares");
            manifest.put("edges",reasons);
        }
        try(var tab=VariantScoreAnalysis.output(dir,"poses.tsv","tile","path","x","y","z")) {
            for(int i=0;i<tiles.size();i++)
                tab.printRecord(tiles.get(i).id(),tiles.get(i).path(),poses[i][0],poses[i][1],poses[i][2]);
        }
        var volume=MacsiqFusion.write(dir.resolve("mosaic.tif"),tiles,poses,cache,method);
        try(var tab=VariantScoreAnalysis.output(dir,"geometry.tsv","origin_x","origin_y","origin_z","width","height","depth",
                "voxel_x_um","voxel_y_um","voxel_z_um","bits","big_tiff","uncovered_voxels")) {
            tab.printRecord(volume.x(),volume.y(),volume.z(),volume.width(),volume.height(),volume.depth(),
                    spacing[0],spacing[1],spacing[2],tiles.get(0).bits(),volume.bigTiff(),volume.emptyVoxels());
        }
        if(volume.emptyVoxels()>0) warnings.add(volume.emptyVoxels()+" mosaic voxels had no input coverage and were written as zero. See geometry.tsv.");
        manifest.put("tile_count",tiles.size());
        manifest.put("tile_table",layout.toAbsolutePath().toString());
        manifest.put("blend",blend);
    }

    private static Object number(double value) {return Double.isFinite(value)?value:"NA";}

    private static List<MacsiqRegistration.Edge> measure(List<MacsiqTile> tiles,MacsiqTile.Cache cache,int xy,int z,
                                                           int samples,double minimum,boolean refine) throws IOException {
        var byX=new ArrayList<Integer>(tiles.size());
        for(int i=0;i<tiles.size();i++) byX.add(i);
        byX.sort(Comparator.comparingDouble(i->tiles.get(i).x()));
        var edges=new ArrayList<MacsiqRegistration.Edge>();
        for(int a=0;a<byX.size();a++) {
            int ia=byX.get(a);
            var t=tiles.get(ia);
            for(int b=a+1;b<byX.size();b++) {
                int ib=byX.get(b);
                if(tiles.get(ib).x()-t.x()>=t.width()+0.5) break;
                var e=MacsiqRegistration.compare(tiles,Math.min(ia,ib),Math.max(ia,ib),cache,xy,z,samples,minimum,refine);
                if(e!=null) edges.add(e);
            }
        }
        return edges;
    }
}
