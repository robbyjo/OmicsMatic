/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class ImageStudioRegions {
    private ImageStudioRegions() {}
    record Plane(Path file, int page) {}
    record Channel(Plane plane, String encoding) {}
    private record Box(int x, int y, int width, int height) {}
    private record Region(ImageStudioBands.Key key, boolean background, Box box, Plane mask, int label) {}
    private record Measured(DoubleSummaryStatistics stats, double border) {}

    static final class Inputs {
        private final Map<Path,String> hashes = new LinkedHashMap<>();
        Path track(Path path) throws IOException {
            path = path.toAbsolutePath().normalize();
            if (!hashes.containsKey(path)) hashes.put(path, FollowupSupport.hash(path));
            return path;
        }
        Map<String,String> verify() throws IOException {
            var result = new LinkedHashMap<String,String>();
            for (var entry : hashes.entrySet()) {
                if (!entry.getValue().equals(FollowupSupport.hash(entry.getKey())))
                    throw new IOException("Input changed during analysis: " + entry.getKey());
                result.put(entry.getKey().toString(),entry.getValue());
            }
            return result;
        }
    }

    private static int integer(CSVRecord row,String column,int minimum) throws IOException {
        int value = Integer.parseInt(ImageStudioBands.field(row,column));
        if (value < minimum) throw new IOException(column + " must be at least " + minimum);
        return value;
    }

    private static Map<String,Channel> channels(Path file, Inputs inputs) throws IOException {
        var result = new LinkedHashMap<String,Channel>();
        try (var table = IntogenTables.open(file,List.of("channel","path","page","encoding"))) {
            for (var row : table) {
                String name = ImageStudioBands.field(row,"channel");
                var image = inputs.track(file.resolveSibling(ImageStudioBands.field(row,"path")));
                String encoding = ImageStudioBands.field(row,"encoding");
                if (!Set.of("linear","binary16","binary16-bits").contains(encoding))
                    throw new IOException("Declare linear, binary16, or binary16-bits as the TIFF channel encoding");
                var channel = new Channel(new Plane(image,integer(row,"page",1)),encoding);
                if (result.putIfAbsent(name,channel)!=null) throw new IOException("Duplicate channel " + name);
            }
        }
        if (result.isEmpty()) throw new IOException("Channel table is empty");
        return result;
    }

    private static List<Region> regions(Path file, Inputs inputs, Set<String> channels) throws IOException {
        var regions = new ArrayList<Region>();
        try (var table = IntogenTables.open(file,List.of("lane","band","channel","role"))) {
            Set<String> header = table.getHeaderMap().keySet();
            boolean boxes = header.containsAll(List.of("x","y","width","height"));
            boolean masks = header.containsAll(List.of("mask","label"));
            if (boxes==masks) throw new IOException("Supply one geometry per table: rectangle columns or mask and label columns");
            for (var row : table) {
                String channel = ImageStudioBands.field(row,"channel");
                if (!channels.contains(channel)) throw new IOException("Unknown channel " + channel);
                var key = new ImageStudioBands.Key("image",ImageStudioBands.field(row,"lane"),ImageStudioBands.field(row,"band"),channel);
                String role = ImageStudioBands.field(row,"role");
                if (!Set.of("band","background").contains(role)) throw new IOException("Use band or background for region role");
                Box box = null;
                Plane mask = null;
                int label = 0;
                if (boxes) box = new Box(integer(row,"x",0),integer(row,"y",0),integer(row,"width",1),integer(row,"height",1));
                else {
                    Path path = inputs.track(file.resolveSibling(ImageStudioBands.field(row,"mask")));
                    mask = new Plane(path,row.isMapped("mask_page") ? integer(row,"mask_page",1) : 1);
                    label = integer(row,"label",1);
                }
                regions.add(new Region(key,role.equals("background"),box,mask,label));
            }
        }
        return regions;
    }

    private static void accept(DoubleSummaryStatistics stats, double value) throws IOException {
        if (!Double.isFinite(value)) throw new IOException("Selected region contains a nonfinite pixel. Supply an unsaturated quantitative export");
        stats.accept(value);
    }

    private static Map<Integer,DoubleSummaryStatistics> maskStats(Plane plane, double[] pixels, int width, int height, Set<Integer> selected) throws IOException {
        var mask = CellProfilerTiff.read(plane.file(),plane.page());
        if (mask.width()!=width || mask.height()!=height) throw new IOException("Label mask dimensions differ from the channel");
        int[] labels = mask.labels();
        var byLabel = new HashMap<Integer,DoubleSummaryStatistics>();
        for (int label : selected) byLabel.put(label,new DoubleSummaryStatistics());
        for (int i=0;i<labels.length;i++) {
            var stats = byLabel.get(labels[i]);
            if (stats!=null) accept(stats,pixels[i]);
        }
        return byLabel;
    }

    private static void inside(Box box, int width, int height) throws IOException {
        if (box.x()<0 || box.y()<0 || (long)box.x()+box.width()>width || (long)box.y()+box.height()>height)
            throw new IOException("ROI or its selected border crosses the image bounds. Check coordinates, dimensions and border width");
    }

    private static DoubleSummaryStatistics boxStats(Box box, double[] pixels, int width) throws IOException {
        var stats = new DoubleSummaryStatistics();
        for (int y=box.y();y<box.y()+box.height();y++)
            for (int x=box.x();x<box.x()+box.width();x++) accept(stats,pixels[y*width+x]);
        return stats;
    }

    private static double border(Box box, double[] pixels, int width, int height, String mode, int size, String sides) throws IOException {
        int dx = sides.equals("top-bottom") ? 0 : size;
        int dy = sides.equals("left-right") ? 0 : size;
        var outer = new Box(box.x()-dx,box.y()-dy,Math.addExact(box.width(),2*dx),Math.addExact(box.height(),2*dy));
        inside(outer,width,height);
        var stats = new DoubleSummaryStatistics();
        double[] values = mode.equals("median") ? new double[Math.toIntExact((long)outer.width()*outer.height()-(long)box.width()*box.height())] : null;
        int index=0;
        for (int y=outer.y();y<outer.y()+outer.height();y++) {
            for (int x=outer.x();x<outer.x()+outer.width();x++) {
                if (x>=box.x() && x<box.x()+box.width() && y>=box.y() && y<box.y()+box.height()) continue;
                double value = pixels[y*width+x];
                accept(stats,value);
                if (values!=null) values[index++]=value;
            }
        }
        if (values==null) return stats.getAverage();
        Arrays.sort(values);
        int mid=values.length/2;
        return values.length%2==1 ? values[mid] : 0.5*values[mid-1]+0.5*values[mid];
    }

    static double fromBinary16(int word) {
        int exponent=(word >>> 10) & 31;
        int fraction=word & 1023;
        double value;
        if (exponent==31) value=fraction==0 ? Double.POSITIVE_INFINITY : Double.NaN;
        else if (exponent==0) value=Math.scalb((double)fraction,-24);
        else value=Math.scalb((double)(1024+fraction),exponent-25);
        return (word & 0x8000)==0 ? value : -value;
    }

    static List<ImageStudioBands.Band> measure(Path channelFile, Path regionFile, Inputs inputs, String mode,
                                               int borderWidth, String sides) throws IOException {
        var channels = channels(channelFile,inputs);
        var regions = regions(regionFile,inputs,channels.keySet());
        var measured = new LinkedHashMap<Region,Measured>();
        var backgrounds = new HashMap<String,DoubleSummaryStatistics>();
        boolean local = mode.equals("average") || mode.equals("median");
        int width=0,height=0;
        for (var entry : channels.entrySet()) {
            var channel = entry.getValue();
            var image = ImageStudioPlane.read(channel);
            if (width!=0 && (width!=image.width() || height!=image.height()))
                throw new IOException("Channel dimensions differ. Supply registered channels from one image");
            width=image.width();
            height=image.height();
            double[] pixels = image.samples();
            var needed = new HashMap<Plane,Set<Integer>>();
            for (var region : regions) if (region.key().channel().equals(entry.getKey()) && region.mask()!=null)
                needed.computeIfAbsent(region.mask(),k->new HashSet<>()).add(region.label());
            var masks = new HashMap<Plane,Map<Integer,DoubleSummaryStatistics>>();
            for (var group : needed.entrySet()) masks.put(group.getKey(),maskStats(group.getKey(),pixels,width,height,group.getValue()));
            for (var region : regions) {
                if (!region.key().channel().equals(entry.getKey())) continue;
                if (region.background() && !mode.equals("user")) throw new IOException("Background shapes are used only with --background user");
                if (local && region.box()==null) throw new IOException("Average and median borders require rectangle ROIs. Use user-defined backgrounds for labeled masks");
                DoubleSummaryStatistics stats;
                if (region.box()!=null) {
                    inside(region.box(),width,height);
                    stats=boxStats(region.box(),pixels,width);
                } else stats=masks.get(region.mask()).get(region.label());
                if (stats.getCount()==0) throw new IOException("Region has no pixels: " + region.key());
                if (region.background()) backgrounds.computeIfAbsent(entry.getKey(),k->new DoubleSummaryStatistics()).accept(stats.getAverage());
                double bg = local ? border(region.box(),pixels,width,height,mode,borderWidth,sides) : Double.NaN;
                if (measured.putIfAbsent(region,new Measured(stats,bg))!=null)
                    throw new IOException("Duplicate region: " + region.key());
            }
        }
        var bands = new ArrayList<ImageStudioBands.Band>();
        for (var r : regions) {
            if (r.background()) continue;
            var m=measured.get(r);
            var stats=m.stats();
            double background=m.border();
            if (mode.equals("user")) {
                var perChannel=backgrounds.get(r.key().channel());
                if (perChannel==null) throw new IOException("Supply a background shape in channel " + r.key().channel());
                background=perChannel.getAverage();
            }
            double signal=stats.getSum()-background*stats.getCount();
            if (!Double.isFinite(stats.getSum()) || (!mode.equals("none") && !Double.isFinite(signal)))
                throw new IOException("Measurement overflow. Check input encoding and intensity units");
            bands.add(new ImageStudioBands.Band(r.key(),Math.toIntExact(stats.getCount()),stats.getSum(),
                    stats.getMin(),stats.getMax(),background,signal));
        }
        return bands;
    }
}
