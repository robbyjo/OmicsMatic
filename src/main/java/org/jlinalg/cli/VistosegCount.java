/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import com.google.gson.JsonParser;

final class VistosegCount {
    static final Set<String> OPTIONS=Set.of("mask","positions","scalefactors","channel","count-mode","out");
    static final String HELP="""
            vistoseg count --mask MAT_OR_MASK_IMAGE --positions SPACE_RANGER_CSV --scalefactors JSON --out NEW
              [--channel NAME] [--count-mode legacy|overlap|centroid]  (default: centroid)
              legacy counts distinct whole nuclei intersecting each spot region (2021).
              overlap counts clipped components and pixel coverage (2022). centroid adds counts of whole-nucleus centroids (2023).
              All positions, including off-tissue spots, use the original full-resolution, one-based MATLAB pixel grid.
              Read dense MATLAB v7.3 integer/logical mask variables or a lossless single-band TIFF/PNG.
            """;
    private static final List<String> HEADER=List.of("barcode","tissue","row","col","imagerow","imagecol");
    private static final List<String> SPACE_RANGER=List.of("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres");
    private VistosegCount() {}
    private record Table(List<List<String>> fields,List<VistosegGeometry.Spot> centers) {}
    private record Channel(String name,VistosegGeometry.Result result) {}

    private static int index(String text) throws IOException {
        double d;
        try { d=Double.parseDouble(text); }
        catch (NumberFormatException ex) { throw new IOException("Invalid pixel coordinate " + text,ex); }
        long i=Math.round(d);
        if (!Double.isFinite(d) || i<1 || i>=Integer.MAX_VALUE)
            throw new IOException("Pixel coordinates must round to positive full-resolution MATLAB indices");
        return (int)i-1;
    }

    private static Table positions(Path file) throws IOException {
        var fields=new ArrayList<List<String>>();
        var centers=new ArrayList<VistosegGeometry.Spot>();
        var seen=new HashSet<String>();
        try (var in=Files.newBufferedReader(file); var parser=CSVFormat.DEFAULT.parse(in)) {
            for (var record : parser) {
                var row=new ArrayList<String>();
                record.forEach(row::add);
                if (record.getRecordNumber()==1 && !row.isEmpty()) {
                    row.set(0,row.get(0).replaceFirst("^\uFEFF",""));
                    if (row.equals(HEADER) || row.equals(SPACE_RANGER)) continue;
                }
                if (row.size()!=6) throw new IOException("Supply the six-column Space Ranger positions file, before any count columns were added");
                if (row.get(0).isBlank() || !seen.add(row.get(0)))
                    throw new IOException("Empty or repeated position barcode on line "+record.getRecordNumber());
                fields.add(row);
                centers.add(new VistosegGeometry.Spot(index(row.get(5)),index(row.get(4))));
            }
        }
        if (fields.isEmpty()) throw new IOException("No spot positions found");
        return new Table(fields,centers);
    }

    private static int radius(Path file) throws IOException {
        try (var in=Files.newBufferedReader(file)) {
            var value=JsonParser.parseReader(in).getAsJsonObject().get("spot_diameter_fullres");
            if (value==null || !value.isJsonPrimitive() || !value.getAsJsonPrimitive().isNumber())
                throw new IOException("Space Ranger scalefactors JSON must contain numeric spot_diameter_fullres");
            double d=value.getAsDouble();
            if (!Double.isFinite(d) || d<=0 || d>=Integer.MAX_VALUE)
                throw new IOException("Invalid full-resolution spot diameter");
            return (int)Math.ceil(d/2);
        } catch (IllegalStateException | com.google.gson.JsonParseException ex) {
            throw new IOException("Invalid Space Ranger scalefactors JSON",ex);
        }
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path mask=Path.of(FollowupSupport.required(opts,"mask"));
        Table table=positions(Path.of(FollowupSupport.required(opts,"positions")));
        int r=radius(Path.of(FollowupSupport.required(opts,"scalefactors")));
        String mode=opts.getOrDefault("count-mode","centroid");
        if (!Set.of("legacy","overlap","centroid").contains(mode)) throw new IOException("Choose --count-mode legacy, overlap or centroid");
        boolean legacy=mode.equals("legacy"),centroid=mode.equals("centroid");
        String channel=opts.get("channel");
        if (channel!=null && !channel.matches("[A-Za-z][A-Za-z0-9_]*")) throw new IOException("Use a valid MATLAB variable name for --channel");
        var channels=new ArrayList<Channel>();
        // Share the connected spot grid across all mask variables without retaining previous images.
        class Grid {
            int width,height;
            VistosegGeometry geometry;
            void read(String name,VistosegMask image) throws IOException {
                if (geometry==null) {
                    width=image.width(); height=image.height();
                    geometry=new VistosegGeometry(table.centers,r,width,height);
                } else if (legacy || image.width()!=width || image.height()!=height) {
                    throw new IOException("Legacy count accepts one mask channel. Multiple channels require identical dimensions and overlap or centroid mode; use --channel to select one");
                }
                channels.add(new Channel(name,geometry.measure(image,centroid,legacy)));
            }
        }
        var grid=new Grid();
        VistosegMask.read(mask,channel,grid::read);
        var header=new ArrayList<>(HEADER);
        for (Channel c:channels) {
            if (legacy) header.add("count");
            else {
                header.add("N"+c.name); header.add("P"+c.name);
                if (centroid) header.add("CN"+c.name);
            }
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("tissue_spot_counts.csv"));
                var csv=new CSVPrinter(writer,CSVFormat.DEFAULT)) {
            csv.printRecord(header);
            for (int i=0;i<table.fields.size();i++) {
                var row=new ArrayList<Object>(table.fields.get(i));
                for (Channel c:channels) {
                    if (legacy) row.add(c.result.intersecting()[i]);
                    else {
                        row.add(c.result.fragments()[i]);
                        row.add(c.result.coverage()[i]);
                        if (centroid) row.add(c.result.centroids()[i]);
                    }
                }
                csv.printRecord(row);
            }
        }
        manifest.put("count_mode",mode);
        manifest.put("radius_fullres_px",r);
        manifest.put("spots",table.fields.size());
        manifest.put("mask_width",grid.width); manifest.put("mask_height",grid.height);
        manifest.put("mask_channels",channels.stream().map(Channel::name).toList());
    }
}
